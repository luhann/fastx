# fastx_nx_curve(): Nx and Lx at each requested step, one row per step per file.
fa = system.file("extdata", "sample.fasta", package = "fastx")
fq_gz = system.file("extdata", "sample.fastq.gz", package = "fastx")

nx = fastx_nx_curve(fa, steps = c(0, 50, 50.5, 80, 81, 95, 100), threads = 1L)
expect_true(is.data.frame(nx))
expect_equal(nrow(nx), 7L)
expect_equal(nx$nx, c(50, 50, 30, 30, 15, 15, 5))
expect_equal(nx$lx, c(1, 1, 2, 2, 3, 3, 4))
expect_true(all(is.na(nx$error)))

# Integer steps (e.g. 1:100) are accepted
nx_int = fastx_nx_curve(fq_gz, steps = c(10L, 50L, 90L, 100L), threads = 1L)
expect_equal(nx_int$nx, c(15, 10, 5, 5))
expect_equal(nx_int$lx, c(1, 2, 4, 4))

# A min_seq_len that drops every sequence gives no rows
expect_equal(nrow(fastx_nx_curve(fa, min_seq_len = 1000L, steps = c(50, 90), threads = 1L)), 0L)

# Invalid steps are rejected
expect_error(fastx_nx_curve(fa, steps = c(50, NA)))
expect_error(fastx_nx_curve(fa, steps = c(-5, 50)))
expect_error(fastx_nx_curve(fa, steps = c(50, 105)))
