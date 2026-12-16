# fastx <img src='man/figures/logo.svg' align="right" height="139" />

`fastx` is an R package for calculating FASTA/FASTQ summary statistics computed in a single streaming pass by a 'Rust' backend
built on the [needletail](https://docs.rs/needletail/latest/needletail/) parser. `fastx` aims to calculate the summary statistics
as fast as possible, using as little memory as possible. On a single thread of an AMD Ryzen 9 5950X,
`fastx_stats()` summarises 1 million 150 bp reads (a 317 MB FASTQ) in about 1 s, or 1.6 s gzip-compressed,
using about 8 MB of memory.

Summary statistics include per-file sequence counts, length distributions, assembly contiguity metrics (N50, L50, N90, L90, auN),
GC and N content, and read quality summaries (mean Phred score, percentage of bases at or above Q20 and Q30).

## Installation

You can install the current version from my r-universe:

```r
install.packages("fastx", repos = c("https://luhann.r-universe.dev", "https://cloud.r-project.org"))
```

If you have cargo installed and would like to build the package from source you can use:

```r
pak::pak("luhann/fastx")
```

## Usage

```r
library(fastx)

# Process many files in parallel (0 = all cores)
options(fastx.threads = 0L)

fa = system.file("extdata", "sample.fasta", package = "fastx")
fq = system.file("extdata", "sample.fastq.gz", package = "fastx")

# One row of summary statistics per file (plain, gzip, bzip2 or xz)
stats = fastx_stats(c(fa, fq))
stats[, c("format", "num_seqs", "total_bp", "n50", "gc_pct", "mean_q", "q30_pct")]
#>   format num_seqs total_bp n50 gc_pct   mean_q q30_pct
#> 1  FASTA        4      100  50     42       NA      NA
#> 2  FASTQ        4       40  10     50 15.56346      50

# Nx curve, e.g. for plotting assembly contiguity
fastx_nx_curve(fa, steps = c(50, 90))

# One row per sequence
fastx_contig_stats(fq)
```

## Contributing

I welcome contributions of all types!

