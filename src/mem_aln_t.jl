"""
Single-end alignment, a Julia-owned copy of BWA's `mem_aln_t`. The CIGAR is copied into a
`Vector{UInt32}` (BAM encoding: `len << 4 | op`, MIDSH => 01234) and the C buffer freed.
"""
struct Alignment
    pos::Int64       # 0-based forward strand 5'-end mapping position
    rid::Cint        # 0-based reference index; <0 for unmapped
    flag::Cint
    is_rev_is_alt_mapq_NM::UInt32 # bits fields
    cigar::Vector{UInt32}
    score::Cint
    sub::Cint
    alt_sc::Cint
end

# Takes ownership of `aln.cigar` (freed). `aln.XA` isn't set by `mem_reg2aln`.
function Alignment(aln::LibBWA.mem_aln_t)
    cigar = Vector{UInt32}(undef, aln.n_cigar)
    GC.@preserve cigar unsafe_copyto!(pointer(cigar), aln.cigar, aln.n_cigar)
    c_free(aln.cigar)
    Alignment(aln.pos, aln.rid, aln.flag, aln.is_rev_is_alt_mapq_NM, cigar, aln.score, aln.sub, aln.alt_sc)
end

function cigar(aln::Alignment)
    io = IOBuffer()
    operations = ('M', 'I', 'D', 'S', 'H')
    for op in aln.cigar
        print(io, op >> 4, operations[(op & 0xf) + 1])
    end
    String(take!(io))
end

position(aln::Alignment) = aln.pos + 1

refname(aln::Alignment, aligner::Aligner) = refname(aligner::Aligner, aln.rid+1)

description(aln::Alignment, aligner::Aligner) = begin
    anns = unsafe_load(aligner.index.bns).anns
    anno = unsafe_load(anns, aln.rid+1).anno
    unsafe_string(anno)
end

# uint32_t is_rev:1, is_alt:1, mapq:8, NM:22; // is_rev: whether on the reverse strand; mapq: mapping quality; NM: edit distance
is_rev(aln::Alignment) = aln.is_rev_is_alt_mapq_NM >> 0 & 0x01 == 0x00000001
is_alt(aln::Alignment) = aln.is_rev_is_alt_mapq_NM >> 1 & 0x01 == 0x00000001
mappingquality(aln::Alignment) = aln.is_rev_is_alt_mapq_NM >> 2 & 0xff
NM(aln::Alignment) = aln.is_rev_is_alt_mapq_NM >> 10 & 0x003fffff

function Base.show(io::IO, aln::Alignment)
    print(io, "Alignment", ':')
    println(io)
    #println(io, "             flag: ", hasflag(record) ? flag(record) : "<missing>")
    println(io, "           strand: ", is_rev(aln) ? "-" : "+")
    println(io, "     reference id: ", aln.rid+1)
    println(io, "         position: ", position(aln))
    println(io, "  mapping quality: ", Int(mappingquality(aln)))
    println(io, "            CIGAR: ", cigar(aln))
end