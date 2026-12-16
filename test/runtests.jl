using BurrowsWheelerAligner
const BWA = BurrowsWheelerAligner
using Test, Random
import BurrowsWheelerAligner.FASTA
import BurrowsWheelerAligner.SAM
import BurrowsWheelerAligner.FASTQ

@testset "BurrowsWheelerAligner.jl" begin
    index_file = joinpath(@__DIR__, "data", "genome.fa")
    idx = BWA.load_index(index_file)
    @test idx.bns != C_NULL

    aligner = BWA.Aligner(index_file)

    record = FASTA.Record("test", "GAGTTTTATCGCTTCCATGACGCAGAAGTTAACACTTTCGGATATTTCTGATGAGTCGAAAAATTATCTT")
    aln = BWA.align(aligner, record)[1]
    @test BWA.position(aln) == 1
    @test BWA.cigar(aln) == "70M"
    @test BWA.mappingquality(aln) == 60
    @test BWA.is_rev(aln) == false
    @test BWA.refname(aln, aligner) == "PhiX"

    # reverse completement
    record = FASTA.Record("test", "AAGATAATTTTTCGACTCATCAGAAATATCCGAAAGTGTTAACTTCTGCGTCATGGAAGCGATAAAACTC")
    aln = BWA.align(aligner, record)[1]
    @test BWA.position(aln) == 1
    @test BWA.cigar(aln) == "70M"
    @test BWA.mappingquality(aln) == 60
    @test BWA.is_rev(aln) == true

    #skip first base
    record = FASTA.Record("test", "AGTTTTATCGCTTCCATGACGCAGAAGTTAACACTTTCGGATATTTCTGATGAGTCGAAAAATTATCTT")
    aln = BWA.align(aligner, record)[1]
    @test BWA.position(aln) == 2

    # 5bp insertion in the middle
    record = FASTA.Record("test", "GAGTTTTATCGCTTCCATGACGCAGAAGTTAACACGGGGGTTTCGGATATTTCTGATGAGTCGAAAAATTATCTT")
    aln = BWA.align(aligner, record)[1]
    @test BWA.cigar(aln) == "35M5I35M"

    # second ref
    record = FASTA.Record("test", "AGCTTTTCATTCTGACTGCAACGGGCAATATGTCTCTGTGTGGATTAAAAAAAGAGTGTCTGATAGCAGC")
    aln = BWA.align(aligner, record)[1]
    @test BWA.cigar(aln) == "70M"
    @test BWA.refname(aln, aligner) == "chr"
    @test BWA.mappingquality(aln) == 60

    # check 0 matches work
    record = FASTA.Record("test", "AACTCCTAGGCCCAGGATGGTAAGTGTGGGCCTAGGGGAGACTGGGAATAGCCCTGGGTCAGGGTCTAGT")
    aln = BWA.align(aligner, record)
    @test length(aln) == 0
    
    # alignments own their CIGAR (#8)
    record = FASTA.Record("test", "GAGTTTTATCGCTTCCATGACGCAGAAGTTAACACTTTCGGATATTTCTGATGAGTCGAAAAATTATCTT")
    f(aligner, record) = BWA.align(aligner, record)[1]
    aln = f(aligner, record)
    GC.gc(); GC.gc()
    @test BWA.cigar(aln) == "70M"
    @inferred BWA.align(aligner, record)
    
    ## pair-end

    aligner = BWA.Aligner(index_file; paired = true, nthreads = 8)

    r1 = FASTA.Record("test1", "TGCGTTTATGGTACGCTGGACTTTGTGGGATACCCTCGCTTTCCTGCTCCTGTTGAGTTTATTGCTGCCG")
    r2 = FASTA.Record("test1", "AAAGGCAAGCGTAAAGGCGCTCGTCTTTGGTATGTAGGTGGTCAACAATTTTAATTGCAGGGGCTTCGGC")

    # test internals
    ptr1 = BWA.convert_identifier(r1) 
    ptr2 = BWA.convert_identifier(r2) 
    @test ptr2 - ptr1 == length(FASTA.identifier(r1)) + 1
    @test unsafe_string(ptr1) == FASTA.identifier(r1)
    @test unsafe_string(ptr2) == FASTA.identifier(r2)

    records = (r1,r2)

    # insert size must be set explicitly
    @test BWA.insert_size(aligner) === nothing
    @test_throws ErrorException BWA.align(aligner, records)
    @test_throws ErrorException BWA.align(aligner, [records])

    # same as bwa mem -I 420,42
    BWA.set_insert_size!(aligner; mean = 420, std = 42)
    pes = BWA.insert_size(aligner)
    @test pes.FR.failed == 0
    @test (pes.FR.low, pes.FR.high) == (252, 588)
    @test all(p.failed == 1 for p in (pes.FF, pes.RF, pes.RR))

    sam1, sam2 = BWA.align(aligner, records)
    # the test pair is FF (both reads forward), so with FR-only it's not a proper pair
    @test SAM.flags(sam1) & 0x2 == 0

    @test SAM.cigar(sam1) == "70M"
    @test SAM.cigar(sam2) == "70M"

    @test SAM.position(sam1) == 561
    @test SAM.position(sam2) == 911
    @inferred BWA.align(aligner, records)

    # BWA converts sequences in place: input records must be left untouched
    @test FASTA.sequence(r1) == "TGCGTTTATGGTACGCTGGACTTTGTGGGATACCCTCGCTTTCCTGCTCCTGTTGAGTTTATTGCTGCCG"
    @test SAM.sequence(String, sam1) == FASTA.sequence(r1)

    # FASTQ: quality is passed through
    q1 = FASTQ.Record("test1", FASTA.sequence(r1), repeat("I", 70))
    q2 = FASTQ.Record("test1", FASTA.sequence(r2), repeat("5", 70))
    s1, s2 = BWA.align(aligner, (q1, q2))
    GC.gc()
    @test SAM.quality(String, s1) == repeat("I", 70)
    @test SAM.quality(String, s2) == repeat("5", 70)
    
    ## pair-end with lots of records
    
    records = Tuple{FASTA.Record,FASTA.Record}[]
    for i in 1:10_000
        n = randstring(rand(10:20))
        r1 = FASTA.Record(n, "TGCGTTTATGGTACGCTGGACTTTGTGGGATACCCTCGCTTTCCTGCTCCTGTTGAGTTTATTGCTGCCG")
        r2 = FASTA.Record(n, "AAAGGCAAGCGTAAAGGCGCTCGTCTTTGGTATGTAGGTGGTCAACAATTTTAATTGCAGGGGCTTCGGC")
        push!(records, (r1,r2))
    end

    # estimation from data
    aligner = BWA.Aligner(index_file; paired = true, nthreads = 8)
    @test_throws ErrorException BWA.estimate_insert_size!(aligner, records[1:2]) # too few pairs
    @test BWA.insert_size(aligner) === nothing

    BWA.estimate_insert_size!(aligner, records)
    pes = BWA.insert_size(aligner)
    @test pes.FF.failed == 0 # both reads map forward
    @test pes.FF.avg == 911 - 561
    @test all(p.failed == 1 for p in (pes.FR, pes.RF, pes.RR))

    alns = BWA.align(aligner, records)
    @time alns = BWA.align(aligner, records)
    @test length(alns) == length(records)
    
    @test SAM.position(alns[end][1]) == 561
    @test SAM.position(alns[end][2]) == 911
    @test SAM.flags(alns[end][1]) & 0x2 != 0 # proper pair with the estimated FF distribution

end
