# fastx_contig_stats(): one row per sequence.
fa = system.file("extdata", "sample.fasta", package = "fastx")
fq_gz = system.file("extdata", "sample.fastq.gz", package = "fastx")

cs_fa = fastx_contig_stats(fa, threads = 1L)
expect_true(is.data.frame(cs_fa))
expect_equal(nrow(cs_fa), 4L)
expect_equal(cs_fa$id, c("contig_1", "contig_2", "contig_3", "contig_4"))
expect_equal(cs_fa$length, c(30, 50, 5, 15))
expect_equal(cs_fa$gc_cnt, c(12, 22, 2, 6))
expect_equal(cs_fa$gc_pct, c(40, 44, 40, 40))
expect_equal(cs_fa$n_cnt, c(1, 2, 0, 0))
expect_true(all(is.na(cs_fa$mean_q)))
expect_true(all(is.na(cs_fa$error)))

cs_fq = fastx_contig_stats(fq_gz, threads = 1L)
expect_equal(nrow(cs_fq), 4L)
expect_equal(cs_fq$id, c("read_1", "read_2", "read_3", "read_4"))
expect_equal(cs_fq$mean_q, c(40, 23.9794001, 20, 10), tolerance = 1e-5)
expect_equal(cs_fq$q20_pct, c(100, 100, 100, 0))
expect_equal(cs_fq$q30_pct, c(100, 100 * 10 / 15, 0, 0), tolerance = 1e-6)

# min_seq_len drops short sequences
cs_filt = fastx_contig_stats(fa, min_seq_len = 10L, threads = 1L)
expect_equal(cs_filt$id, c("contig_1", "contig_2", "contig_4"))
