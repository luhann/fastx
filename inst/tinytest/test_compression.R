# Compressed input. Each compressed fixture holds the plain FASTQ as two
# concatenated streams, as written by parallel compressors such as pigz and
# pbzip2, so a decoder that stops after the first stream would undercount.
fq = system.file("extdata", "sample.fastq", package = "fastx")
fq_gz = system.file("extdata", "sample.fastq.gz", package = "fastx")
fq_bz2 = system.file("extdata", "sample.fastq.bz2", package = "fastx")
fq_xz = system.file("extdata", "sample.fastq.xz", package = "fastx")

# gzip, bzip2 and xz give the same statistics as the plain file
st = fastx_stats(c(fq, fq_gz, fq_bz2, fq_xz), threads = 1L)
expect_true(all(is.na(st$error)))
cols_no_file = setdiff(names(st), "file")
expect_equal(st[2, cols_no_file], st[1, cols_no_file], check.attributes = FALSE)
expect_equal(st[3, cols_no_file], st[1, cols_no_file], check.attributes = FALSE)
expect_equal(st[4, cols_no_file], st[1, cols_no_file], check.attributes = FALSE)

# An archive with no data in it counts as an empty file; a truncated archive
# and a zstd file are reported in `error`
empty_xz = tempfile(fileext = ".fastq.xz")
close(xzfile(empty_xz, "wb"))
empty_bz2 = tempfile(fileext = ".fastq.bz2")
close(bzfile(empty_bz2, "wb"))
cut_xz = tempfile(fileext = ".fastq.xz")
xz_bytes = readBin(fq_xz, "raw", file.size(fq_xz))
writeBin(xz_bytes[seq_len(length(xz_bytes) %/% 3)], cut_xz)
zst = tempfile(fileext = ".fastq.zst")
writeBin(as.raw(c(0x28, 0xb5, 0x2f, 0xfd, 0, 0, 0, 0)), zst)

st_arch = fastx_stats(c(empty_xz, empty_bz2, cut_xz, zst), threads = 1L)
# The empty archives still have headers, so they are not 0-byte files
expect_true(all(file.size(c(empty_xz, empty_bz2)) > 0))
expect_equal(st_arch$num_seqs[1:2], c(0, 0))
expect_true(all(is.na(st_arch$error[1:2])))
expect_true(is.na(st_arch$num_seqs[3]))
expect_false(is.na(st_arch$error[3]))
expect_true(grepl("zstd", st_arch$error[4]))
unlink(c(empty_xz, empty_bz2, cut_xz, zst))
