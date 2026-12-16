fa    <- system.file("extdata", "sample.fasta", package = "fastx")
fq    <- system.file("extdata", "sample.fastq", package = "fastx")
fq_gz <- system.file("extdata", "sample.fastq.gz", package = "fastx")

# -------------------------------------------------------------------------
# 1. fastx_stats()
# -------------------------------------------------------------------------
st <- fastx_stats(c(fa, fq, fq_gz), threads = 1L)
expect_true(is.data.frame(st))
expect_equal(nrow(st), 3L)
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

# FASTQ row & multi-member FASTQ.gz equivalence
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

cols_no_file <- setdiff(names(st), "file")
expect_equal(st[2, cols_no_file], st[3, cols_no_file], check.attributes = FALSE)

# min_seq_len filtering & all-filtered file
st_filt <- fastx_stats(fa, min_seq_len = 10L, threads = 1L)
expect_equal(st_filt$num_seqs, 3)
expect_equal(st_filt$total_bp, 95)
expect_equal(st_filt$min_len, 15)

st_none <- fastx_stats(fa, min_seq_len = 1000L, threads = 1L)
expect_equal(st_none$format, "FASTA")
expect_equal(st_none$num_seqs, 0)
expect_equal(st_none$total_bp, 0)
expect_true(is.na(st_none$n50))
expect_true(is.na(st_none$error))

# 0-byte empty file, missing file, and NA path handling in one batch
empty_tmp <- tempfile(fileext = ".fasta")
file.create(empty_tmp)

st_edge <- fastx_stats(c(empty_tmp, "nonexistent_fastx_file.fq", NA_character_), threads = 1L)
expect_equal(nrow(st_edge), 3L)
expect_equal(st_edge$num_seqs[1], 0)
expect_equal(st_edge$total_bp[1], 0)
expect_true(is.na(st_edge$format[1]))
expect_true(is.na(st_edge$error[1]))

expect_true(is.na(st_edge$num_seqs[2]))
expect_false(is.na(st_edge$error[2]))
expect_true(is.na(st_edge$num_seqs[3]))
expect_equal(st_edge$error[3], "NA path")

# Phred+64 error capture on Phred+33 data
st_bad_phred <- fastx_stats(fq, phred_offset = 64L, threads = 1L)
expect_true(is.na(st_bad_phred$mean_q[1]))
expect_false(is.na(st_bad_phred$error[1]))

# Empty character(0) input & multi-threaded (CRAN-safe 2 threads) consistency
st_zero <- fastx_stats(character(0), threads = 1L)
expect_true(is.data.frame(st_zero))
expect_equal(nrow(st_zero), 0L)
expect_equal(ncol(st_zero), 20L)

expect_equal(fastx_stats(c(fa, fq_gz), threads = 2L), fastx_stats(c(fa, fq_gz), threads = 1L))

# bzip2 & xz input: both fixtures are two concatenated streams (as written by
# parallel compressors such as pbzip2) and must match the plain FASTQ
fq_bz2 <- system.file("extdata", "sample.fastq.bz2", package = "fastx")
fq_xz  <- system.file("extdata", "sample.fastq.xz", package = "fastx")
st_packed <- fastx_stats(c(fq, fq_bz2, fq_xz), threads = 1L)
expect_true(all(is.na(st_packed$error)))
expect_equal(st_packed[2, cols_no_file], st_packed[1, cols_no_file], check.attributes = FALSE)
expect_equal(st_packed[3, cols_no_file], st_packed[1, cols_no_file], check.attributes = FALSE)

# Empty archives count as empty files; truncated archives and zstd are errors
empty_xz <- tempfile(fileext = ".fastq.xz")
close(xzfile(empty_xz, "wb"))
empty_bz2 <- tempfile(fileext = ".fastq.bz2")
close(bzfile(empty_bz2, "wb"))
cut_xz <- tempfile(fileext = ".fastq.xz")
xz_bytes <- readBin(fq_xz, "raw", file.size(fq_xz))
writeBin(xz_bytes[seq_len(length(xz_bytes) %/% 3)], cut_xz)
zst <- tempfile(fileext = ".fastq.zst")
writeBin(as.raw(c(0x28, 0xb5, 0x2f, 0xfd, 0, 0, 0, 0)), zst)

st_arch <- fastx_stats(c(empty_xz, empty_bz2, cut_xz, zst), threads = 1L)
expect_true(all(file.size(c(empty_xz, empty_bz2)) > 0))
expect_equal(st_arch$num_seqs[1:2], c(0, 0))
expect_true(all(is.na(st_arch$error[1:2])))
expect_true(is.na(st_arch$num_seqs[3]))
expect_false(is.na(st_arch$error[3]))
expect_true(grepl("zstd", st_arch$error[4]))
unlink(c(empty_xz, empty_bz2, cut_xz, zst))

# Argument validation errors
expect_error(fastx_stats(123))
expect_error(fastx_stats(fa, min_seq_len = -1L))
expect_error(fastx_stats(fa, phred_offset = 300L))
expect_error(fastx_stats(fa, threads = -1L))

# -------------------------------------------------------------------------
# 2. fastx_nx_curve()
# -------------------------------------------------------------------------
nx <- fastx_nx_curve(fa, steps = c(0, 50, 50.5, 80, 81, 95, 100), threads = 1L)
expect_true(is.data.frame(nx))
expect_equal(nrow(nx), 7L)
expect_equal(nx$nx, c(50, 50, 30, 30, 15, 15, 5))
expect_equal(nx$lx, c(1, 1, 2, 2, 3, 3, 4))
expect_true(all(is.na(nx$error)))

# Integer sequence steps (e.g. 1:100) coerce cleanly
nx_int <- fastx_nx_curve(fq_gz, steps = c(10L, 50L, 90L, 100L), threads = 1L)
expect_equal(nx_int$nx, c(15, 10, 5, 5))
expect_equal(nx_int$lx, c(1, 2, 4, 4))

# Empty files emit 0 curve points; unreadable files emit 1 error row
nx_edge <- fastx_nx_curve(c(empty_tmp, "nonexistent_fastx_file.fa"), steps = c(50, 90), threads = 1L)
expect_equal(nrow(nx_edge), 1L)
expect_true(is.na(nx_edge$nx[1]))
expect_false(is.na(nx_edge$error[1]))

expect_equal(nrow(fastx_nx_curve(fa, min_seq_len = 1000L, steps = c(50, 90), threads = 1L)), 0L)
expect_equal(nrow(fastx_nx_curve(character(0), threads = 1L)), 0L)

# Invalid steps rejected fast
expect_error(fastx_nx_curve(fa, steps = c(50, NA)))
expect_error(fastx_nx_curve(fa, steps = c(-5, 50)))
expect_error(fastx_nx_curve(fa, steps = c(50, 105)))

# -------------------------------------------------------------------------
# 3. fastx_contig_stats()
# -------------------------------------------------------------------------
cs_fa <- fastx_contig_stats(fa, threads = 1L)
expect_true(is.data.frame(cs_fa))
expect_equal(nrow(cs_fa), 4L)
expect_equal(cs_fa$id, c("contig_1", "contig_2", "contig_3", "contig_4"))
expect_equal(cs_fa$length, c(30, 50, 5, 15))
expect_equal(cs_fa$gc_cnt, c(12, 22, 2, 6))
expect_equal(cs_fa$gc_pct, c(40, 44, 40, 40))
expect_equal(cs_fa$n_cnt, c(1, 2, 0, 0))
expect_true(all(is.na(cs_fa$mean_q)))
expect_true(all(is.na(cs_fa$error)))

cs_fq <- fastx_contig_stats(fq_gz, threads = 1L)
expect_equal(nrow(cs_fq), 4L)
expect_equal(cs_fq$id, c("read_1", "read_2", "read_3", "read_4"))
expect_equal(cs_fq$mean_q, c(40, 23.9794001, 20, 10), tolerance = 1e-5)
expect_equal(cs_fq$q20_pct, c(100, 100, 100, 0))
expect_equal(cs_fq$q30_pct, c(100, 100 * 10 / 15, 0, 0), tolerance = 1e-6)

# Multi-file batch + filtering + error row
cs_filt <- fastx_contig_stats(fa, min_seq_len = 10L, threads = 1L)
expect_equal(cs_filt$id, c("contig_1", "contig_2", "contig_4"))

cs_edge <- fastx_contig_stats(c(empty_tmp, "nonexistent_fastx_file.fa"), threads = 2L)
expect_equal(nrow(cs_edge), 1L)
expect_true(is.na(cs_edge$id[1]))
expect_false(is.na(cs_edge$error[1]))

expect_equal(nrow(fastx_contig_stats(character(0), threads = 1L)), 0L)
unlink(empty_tmp)
