#' Summary statistics for each contig in FASTA/FASTQ files
#'
#' @param paths Character vector of file paths.
#' @param min_seq_len Minimum sequence length to include.
#' @param phred_offset Quality offset
#' @param threads Number of parallel threads to use.
#' @return A data.frame with one row per contig in each input file.
#' @export
fastx_contig_stats = function(paths, min_seq_len = 0L, phred_offset = 33L, threads = getOption("fastx.threads", 1L)) {
  stopifnot(is.character(paths))
  fastx_contig_stats_rs(
    path.expand(paths),
    as.integer(min_seq_len),
    as.integer(phred_offset),
    as.integer(threads)
  )
}
