#' nx curves for FASTA/FASTQ files
#'
#' @param paths Character vector of file paths.
#' @param min_seq_len Minimum sequence length to include.
#' @param steps Steps of the nx curve to compute.
#' @param threads Number of parallel threads to use.
#' @return A data.frame with one row per input file.
#' @export
fastx_nx_curve = function(paths, min_seq_len = 0L, steps = seq(0, 100, 10), threads = getOption("fastx.threads", 1L)) {
  stopifnot(is.character(paths))
  fastx_nx_curve_rs(
    path.expand(paths),
    as.integer(min_seq_len),
    as.double(steps),
    as.integer(threads)
  )
}
