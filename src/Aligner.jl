mutable struct Aligner
    index::LibBWA.bwaidx_t
    opt::Ptr{LibBWA.mem_opt_t}
    # Insert size distribution for the 4 orientations (FF, FR, RF, RR), see `mem_pestat_t`.
    # `nothing` until set with `estimate_insert_size!` or `set_insert_size!`.
    pes0::Union{Nothing, Vector{LibBWA.mem_pestat_t}}

    function Aligner(index_file; paired = false, nthreads=2)

        aligner = new(
            load_index(index_file),
            LibBWA.mem_opt_init(),
            nothing,
        )

        paired && pairend_flag!(aligner)
        nthreads!(aligner, nthreads)
        aligner
    end
end

## insert size distribution (pes0)

# typedef struct {
# 	int low, high;   // lower and upper bounds within which a read pair is considered to be properly paired
# 	int failed;      // non-zero if the orientation is not supported by sufficient data
# 	double avg, std; // mean and stddev of the insert size distribution
# } mem_pestat_t;

const ORIENTATIONS = ("FF", "FR", "RF", "RR")

"""
    estimate_insert_size!(aligner::Aligner, pairs::AbstractVector)

Estimate the insert size distribution from a sample of read pairs (a vector of
`(read1, read2)` tuples) and store it in `aligner`, using BWA's `mem_pestat`.
This (or [`set_insert_size!`](@ref)) must be called before paired-end alignment.

Only pairs where both reads map uniquely to the same reference are used, and an
orientation needs at least 10 such pairs. To get estimates comparable to `bwa mem`
use a sample of the same order as its batches (~10k pairs or more).

Call it again (or `set_insert_size!`) when switching to a library with a different
insert size.
"""
function estimate_insert_size!(aligner::Aligner, pairs::AbstractVector)
    isempty(pairs) && throw(ArgumentError("cannot estimate insert size from an empty sample"))

    # regions must be interleaved: r1, r2, r1, r2, ...
    regs = Vector{LibBWA.mem_alnreg_v}(undef, 2 * length(pairs))
    n_aligned = 0
    pes = Vector{LibBWA.mem_pestat_t}(undef, 4)
    try
        for (i, (r1, r2)) in enumerate(pairs)
            regs[2i-1] = align_regions(aligner, r1); n_aligned += 1
            regs[2i]   = align_regions(aligner, r2); n_aligned += 1
        end
        l_pac = unsafe_load(aligner.index.bns).l_pac
        GC.@preserve regs pes begin
            LibBWA.mem_pestat(aligner.opt, l_pac, length(regs), pointer(regs), pointer(pes))
        end
    finally
        for i in 1:n_aligned
            ccall((:free, LibBWA.libbwa), Cvoid, (Ptr{LibBWA.mem_alnreg_t},), regs[i].a)
        end
    end

    all(p -> p.failed != 0, pes) && error(
        "Insert size estimation failed for all orientations ($(length(pairs)) pairs). " *
        "Use a larger sample, or set the distribution manually with `set_insert_size!`."
    )
    aligner.pes0 = pes
    aligner
end

"""
    set_insert_size!(aligner::Aligner; mean, std = 0.1mean, high, low)

Set the insert size distribution manually, equivalent to `bwa mem -I mean,std,high,low`.
Only the FR orientation is enabled. `high` and `low` default to `mean ± 4std`.
"""
function set_insert_size!(aligner::Aligner; mean::Real, std::Real = 0.1mean,
                          high::Integer = floor(Int, mean + 4std + 0.499),
                          low::Integer = floor(Int, mean - 4std + 0.499))
    pes = [LibBWA.mem_pestat_t(0, 0, 1, 0.0, 0.0) for _ in 1:4] # all orientations failed...
    pes[2] = LibBWA.mem_pestat_t(max(low, 1), high, 0, mean, std) # ...except FR
    aligner.pes0 = pes
    aligner
end

"""
    insert_size(aligner::Aligner)

Return the insert size distribution stored in `aligner` (or `nothing` if not set), as a
`NamedTuple` mapping each orientation (`FF`, `FR`, `RF`, `RR`) to its `mem_pestat_t`.
"""
insert_size(aligner::Aligner) = aligner.pes0 === nothing ? nothing :
    NamedTuple{Symbol.(ORIENTATIONS)}(Tuple(aligner.pes0))

function check_insert_size(aligner::Aligner)
    aligner.pes0 === nothing && error(
        "Insert size distribution not set. Call `estimate_insert_size!(aligner, pairs)` " *
        "with a sample of read pairs, or `set_insert_size!(aligner; mean, std)`."
    )
    aligner.pes0
end

flag!(aligner::Aligner, flag) = unsafe_store!(Ptr{Cint}(aligner.opt + fieldoffset(LibBWA.mem_opt_t, 14)), flag)
pairend_flag!(aligner::Aligner) = flag!(aligner::Aligner, LibBWA.MEM_F_PE)

nthreads!(aligner::Aligner, n) = unsafe_store!(Ptr{Cint}(aligner.opt + fieldoffset(LibBWA.mem_opt_t, 22)), n)

refname(aligner::Aligner, reference_id::Int) = begin
    @assert reference_id > 0
    anns = unsafe_load(aligner.index.bns).anns
    name = unsafe_load(anns, reference_id).name
    unsafe_string(name)
end

reflength(aligner::Aligner, reference_id::Int) = begin
    @assert reference_id > 0
    anns = unsafe_load(aligner.index.bns).anns
    unsafe_load(anns, reference_id).len
end

number_of_references(aligner::Aligner) = unsafe_load(aligner.index.bns).n_seqs

function header(aligner::Aligner) 
    SAM.Header(vcat(
        SAM.MetaInfo("HD", ["VN" => "1.0", "SO" => "coordinate"]),
        [SAM.MetaInfo("SQ", ["SN" => refname(aligner, i), "LN" => reflength(aligner, i)]) for i in 1:number_of_references(aligner)],
        SAM.MetaInfo("PG", ["ID" => "BWA_jll", "PN" => "BWA_jll", "VN" => "0.7.17+0"]),
    ))
end

c_free(ptr::Ptr) = ccall((:free, LibBWA.libbwa), Cvoid, (Ptr{Cvoid},), ptr)

seq_pointer(record::Union{FASTA.Record, FASTQ.Record}) =
    Base.unsafe_convert(Ptr{Cchar}, record.data) + (first(FASTX.seq_data_part(record, 1:seqsize(record)))-1)*sizeof(Cchar)

# Alignment regions of a single read, caller must free `.a`
function align_regions(aligner::Aligner, record::Union{FASTA.Record, FASTQ.Record})
    GC.@preserve record begin
        LibBWA.mem_align1(aligner.opt, aligner.index.bwt, aligner.index.bns, aligner.index.pac, seqsize(record), seq_pointer(record))
    end
end

# https://github.com/lh3/bwa/blob/master/example.c#L37
function align(aligner::Aligner, record::Union{FASTA.Record, FASTQ.Record})

    GC.@preserve record begin

        seq_ptr = seq_pointer(record)
        seq_l = seqsize(record)

        ar = align_regions(aligner, record)

        alns = Vector{Alignment}(undef, ar.n)
        try
            for i in eachindex(alns)
                ptr = ar.a + (i-1)*sizeof(LibBWA.mem_alnreg_t)
                alns[i] = Alignment(LibBWA.mem_reg2aln(aligner.opt, aligner.index.bns, aligner.index.pac, seq_l, seq_ptr, ptr))
            end
        finally
            c_free(ar.a)
        end
    end
    alns
end

## pair-end


""" Buffer to hold read names """
mutable struct IdentifierBuffer
    free_idx::Int
    data::Vector{Cchar}

    IdentifierBuffer() = new(1, zeros(Cchar, 10_000 * 100)) # will hold 10k names of length 100
end

reset!(x::IdentifierBuffer) = x.free_idx = 1

global const identifierbuffer = IdentifierBuffer() 

# For 10_000 reads went from 
# 0.386775 seconds (280.01 k allocations: 341.492 MiB, 3.52% gc time)
# to
# 0.387009 seconds (260.01 k allocations: 340.271 MiB, 3.01% gc time)
# worth ?
function convert_identifier(record) 

    name = FASTX.identifier(record)
    
    # -------- x----------------------x0x00 ------
    #          start     - name -   end     next free_idx
    idx_start = identifierbuffer.free_idx
    idx_end = idx_start + length(name) - 1 

    idx_end+1 > length(identifierbuffer.data) && error("Too many reads to fit in IdentifierBuffer, reduce the number of reads.")

    buffer_idx = idx_start:idx_end
    #@assert length(name) == length(buffer_idx)

    for (in, ib) in zip(eachindex(name), buffer_idx)
        identifierbuffer.data[ib] = Cchar(name[in])
    end
    identifierbuffer.data[idx_end + 1] = 0x00
    identifierbuffer.free_idx = idx_end + 2
    
    unsafe_convert(Ptr{Cchar}, identifierbuffer.data) + sizeof(Cchar) * (idx_start-1)
end

# BWA reads the quality string without modifying it, so point directly into the record.
# Only valid while `record` is preserved.
quality_pointer(record::FASTA.Record) = Ptr{Cchar}(C_NULL)
quality_pointer(record::FASTQ.Record) =
    Ptr{Cchar}(pointer(record.data, first(FASTQ.quality_indices(record, 1:seqsize(record)))))

# BWA converts the input sequence to 2-bit encoding *in place*, so it can't point into the
# record: copy it into `buf` at `offset` (null terminated). Only valid while `buf` and
# `record` are preserved.
function bseq1_t(record::Union{FASTA.Record, FASTQ.Record}, name_ptr::Ptr{Cchar}, id::Int,
                 buf::Vector{UInt8}, offset::Int)
    l_seq = seqsize(record)
    l_seq > 0 && copyto!(buf, offset, record.data, first(FASTX.seq_data_part(record, 1:l_seq)), l_seq)
    buf[offset + l_seq] = 0x00
    LibBWA.bseq1_t(
        l_seq,
        id,
        name_ptr,
        Ptr{Cchar}(C_NULL), # comment
        Ptr{Cchar}(pointer(buf, offset)),
        quality_pointer(record),
        Ptr{Cchar}(C_NULL), # sam, allocated by BWA
    )
end

# Parse the first line of the SAM output allocated by BWA (one copy, owned by the record).
function sam_record(sam::Ptr{Cchar})
    sam == C_NULL && error("BWA did not produce a SAM record")
    len = ccall(:strcspn, Csize_t, (Ptr{Cchar}, Cstring), sam, "\n")
    data = Vector{UInt8}(undef, len)
    GC.@preserve data unsafe_copyto!(pointer(data), Ptr{UInt8}(sam), len)
    SAM.Record(data)
end

align(aligner::Aligner, records::Union{Tuple{FASTA.Record, FASTA.Record}, Tuple{FASTQ.Record, FASTQ.Record}}) =
    align_pairs(aligner, (records,))[1]

align(aligner::Aligner, records::AbstractVector{<:Union{Tuple{FASTA.Record, FASTA.Record}, Tuple{FASTQ.Record, FASTQ.Record}}}) =
    align_pairs(aligner, records)

# `records` is an indexable collection of (read1, read2) tuples
function align_pairs(aligner::Aligner, records)

    pes0 = check_insert_size(aligner)
    n_pairs = length(records)

    # As I need to add a null terminator to IDs, I need to allocate a new array and avoid it
    # being GC'ed. I use a global array to hold names.
    reset!(identifierbuffer)

    # one buffer holding copies of all sequences
    buf = Vector{UInt8}(undef, sum(r -> seqsize(r[1]) + seqsize(r[2]) + 2, records; init = 0))
    seqs = Vector{LibBWA.bseq1_t}(undef, 2n_pairs)
    offset = 1
    for (i, r) in enumerate(records)
        seqs[2i-1] = bseq1_t(r[1], convert_identifier(r[1]), 1, buf, offset)
        offset += seqsize(r[1]) + 1
        seqs[2i]   = bseq1_t(r[2], convert_identifier(r[2]), 2, buf, offset)
        offset += seqsize(r[2]) + 1
    end

    out = Vector{Tuple{SAM.Record, SAM.Record}}(undef, n_pairs)

    GC.@preserve seqs records buf identifierbuffer pes0 begin
        try
            n_processed = 0
            LibBWA.mem_process_seqs(
                aligner.opt, aligner.index.bwt, aligner.index.bns, aligner.index.pac, n_processed,
                length(seqs), pointer(seqs), pointer(pes0)
            )
            for i in 1:n_pairs
                out[i] = (sam_record(seqs[2i-1].sam), sam_record(seqs[2i].sam))
            end
        finally
            # SAM strings are malloc'ed by BWA
            for s in seqs
                s.sam != C_NULL && c_free(s.sam)
            end
        end
    end

    out
end

