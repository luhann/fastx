# fastx_stats(): one row of summary statistics per file.
fa = system.file("extdata", "sample.fasta", package = "fastx")
fq = system.file("extdata", "sample.fastq", package = "fastx")
fq_gz = system.file("extdata", "sample.fastq.gz", package = "fastx")

st = fastx_stats(c(fa, fq), threads = 1L)
expect_true(is.data.frame(st))
expect_equal(nrow(st), 2L)
expect_equal(ncol(st), 20L)

# FASTA row
expect_equal(st$format[1], "FASTA")
expect_equal(st$num_seqs[1], 4)
expect_equal(st$total_bp[1], 100)
expect_equal(st$min_len[1], 5)
expect_equal(st$mean_len[1], 25)
expect_equal(st$max_len[1], 50)
expect_equal(st$n50[1], 50)
expect_equal(st$l50[1], 1)
expect_equal(st$n90[1], 15)
expect_equal(st$l90[1], 3)
expect_equal(st$aun[1], 36.5)
expect_equal(st$gc_cnt[1], 42)
expect_equal(st$gc_pct[1], 42)
expect_equal(st$n_cnt[1], 3)
expect_equal(st$n_pct[1], 3)
expect_true(is.na(st$mean_q[1]))
expect_true(is.na(st$q20_pct[1]))
expect_true(is.na(st$q30_pct[1]))
expect_true(is.na(st$error[1]))

# FASTQ row
expect_equal(st$format[2], "FASTQ")
expect_equal(st$num_seqs[2], 4)
expect_equal(st$total_bp[2], 40)
expect_equal(st$n50[2], 10)
expect_equal(st$l50[2], 2)
expect_equal(st$n90[2], 5)
expect_equal(st$l90[2], 4)
expect_equal(st$aun[2], 11.25)
expect_equal(st$gc_pct[2], 50)
expect_equal(st$n_pct[2], 5)
expect_equal(st$q20_pct[2], 75)
expect_equal(st$q30_pct[2], 50)
expect_equal(st$mean_q[2], 15.5634593, tolerance = 1e-6)

# min_seq_len drops short sequences; dropping all of them leaves a row of zeros
st_filt = fastx_stats(fa, min_seq_len = 10L, threads = 1L)
expect_equal(st_filt$num_seqs, 3)
expect_equal(st_filt$total_bp, 95)
expect_equal(st_filt$min_len, 15)

st_none = fastx_stats(fa, min_seq_len = 1000L, threads = 1L)
expect_equal(st_none$format, "FASTA")
expect_equal(st_none$num_seqs, 0)
expect_equal(st_none$total_bp, 0)
expect_true(is.na(st_none$n50))
expect_true(is.na(st_none$error))

# Reading Phred+33 data as Phred+64 is reported in `error`, not raised
st_bad_phred = fastx_stats(fq, phred_offset = 64L, threads = 1L)
expect_true(is.na(st_bad_phred$mean_q[1]))
expect_false(is.na(st_bad_phred$error[1]))

# Two threads (the most CRAN allows) give the same result as one
expect_equal(fastx_stats(c(fa, fq_gz), threads = 2L), fastx_stats(c(fa, fq_gz), threads = 1L))

# Argument validation
expect_error(fastx_stats(123))
expect_error(fastx_stats(fa, min_seq_len = -1L))
expect_error(fastx_stats(fa, phred_offset = 300L))
expect_error(fastx_stats(fa, threads = -1L))
