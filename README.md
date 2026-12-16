# BurrowsWheelerAligner

[![Build Status](https://github.com/jonathanBieler/BurrowsWheelerAligner.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/jonathanBieler/BurrowsWheelerAligner.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/jonathanBieler/BurrowsWheelerAligner.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/jonathanBieler/BurrowsWheelerAligner.jl)

Minimal WIP bindings for bwa (https://github.com/lh3/bwa)

**Warning** : This package is still experimental, double check that the results are correct.
Make sure you use the same version of BWA as https://github.com/JuliaBinaryWrappers/BWA_jll.jl (0.7.17) to generate the reference index.

## Usage
### Single read alignment 

```julia
using BurrowsWheelerAligner
const BWA = BurrowsWheelerAligner
import BWA.FASTA

# this folder include all the files generate by `bwa index`
index_file = joinpath(@__DIR__, "data", "genome.fa")

aligner = BWA.Aligner(index_file)

record = FASTA.Record(""">test\nGAGTTTTATCGCTTCCATGACGCAGAAGTTAACACTTTCGGATATTTCTGATGAGTCGAAAAATTATCTT""")
aln = BWA.align(aligner, record)[1]

@assert BWA.position(aln) == 1
@assert BWA.cigar(aln) == "70M"
@assert BWA.mappingquality(aln) == 60
@assert BWA.is_rev(aln) == false
@assert BWA.refname(aln, aligner) == "PhiX"
```

### Paired-end alignment 

In paired-end mode `align` will return `SAM` records (and return only the primary alignement).

The insert size distribution must be set before aligning pairs, either estimated from a sample of read pairs (like `bwa mem` does on each batch), or set manually :

```julia
    aligner = BWA.Aligner(index_file; paired = true, nthreads = 8)

    # estimate from a sample of (read1, read2) tuples, ideally ~10k pairs or more
    BWA.estimate_insert_size!(aligner, sample_pairs)

    # or set it manually, equivalent to `bwa mem -I 420,42` (only the FR orientation is enabled)
    BWA.set_insert_size!(aligner; mean = 420, std = 42)

    BWA.insert_size(aligner) # inspect the distribution for each orientation (FF, FR, RF, RR)

    r1 = FASTA.Record("test1", "TGCGTTTATGGTACGCTGGACTTTGTGGGATACCCTCGCTTTCCTGCTCCTGTTGAGTTTATTGCTGCCG")
    r2 = FASTA.Record("test1", "AAAGGCAAGCGTAAAGGCGCTCGTCTTTGGTATGTAGGTGGTCAACAATTTTAATTGCAGGGGCTTCGGC")
    
    sam1, sam2 = BWA.align(aligner, (r1,r2))
```

Calling `align` on pairs before the insert size is set throws an error. Call `estimate_insert_size!` or `set_insert_size!` again when switching to a library with a different insert size.

Multithreading can be used by providing an array of paired records :

```julia
    using Random
    records = Tuple{FASTA.Record,FASTA.Record}[]
    for i in 1:1000
        n = randstring(rand(10:20))
        r1 = FASTA.Record(n, "TGCGTTTATGGTACGCTGGACTTTGTGGGATACCCTCGCTTTCCTGCTCCTGTTGAGTTTATTGCTGCCG")
        r2 = FASTA.Record(n, "AAAGGCAAGCGTAAAGGCGCTCGTCTTTGGTATGTAGGTGGTCAACAATTTTAATTGCAGGGGCTTCGGC")
        push!(records, (r1,r2))
    end

    BWA.estimate_insert_size!(aligner, records)
    alns = BWA.align(aligner, records)
```

### Additional methods

The aligner mode can be switched with :

`BWA.flag!(aligner, BWA.LibBWA.MEM_F_PE)`
`BWA.flag!(aligner, BWA.LibBWA.MEM_F_NOPAIRING)`
