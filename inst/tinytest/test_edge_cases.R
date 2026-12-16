# Inputs with nothing to read, for all three functions: a 0-byte file, a
# missing file, an NA path, and no paths at all. A problem with one file is
# reported in its `error` column rather than raised, so the rest of the batch
# still runs.
empty = tempfile(fileext = ".fasta")
file.create(empty)
missing = "nonexistent_fastx_file.fa"

# fastx_stats() gives one row per path: zero counts for the empty file, and an
# error for the missing file and the NA path
st = fastx_stats(c(empty, missing, NA_character_), threads = 1L)
expect_equal(nrow(st), 3L)
expect_equal(st$num_seqs[1], 0)
expect_equal(st$total_bp[1], 0)
expect_true(is.na(st$format[1]))
expect_true(is.na(st$error[1]))
expect_true(is.na(st$num_seqs[2]))
expect_false(is.na(st$error[2]))
expect_true(is.na(st$num_seqs[3]))
expect_equal(st$error[3], "NA path")

# fastx_nx_curve() and fastx_contig_stats() give no rows for the empty file
# and one error row for the missing file
nx = fastx_nx_curve(c(empty, missing), steps = c(50, 90), threads = 1L)
expect_equal(nrow(nx), 1L)
expect_true(is.na(nx$nx[1]))
expect_false(is.na(nx$error[1]))

cs = fastx_contig_stats(c(empty, missing), threads = 2L)
expect_equal(nrow(cs), 1L)
expect_true(is.na(cs$id[1]))
expect_false(is.na(cs$error[1]))

# No paths gives an empty data frame
st_zero = fastx_stats(character(0), threads = 1L)
expect_true(is.data.frame(st_zero))
expect_equal(nrow(st_zero), 0L)
expect_equal(ncol(st_zero), 20L)
expect_equal(nrow(fastx_nx_curve(character(0), threads = 1L)), 0L)
expect_equal(nrow(fastx_contig_stats(character(0), threads = 1L)), 0L)

unlink(empty)
