#' Decide which samples a contaminated cellUMI is removed from
#'
#' @description
#' Applies a read-fraction rule to each cellUMI that appears in several
#' samples:
#'
#' * If one sample holds at least `contamination_threshold` of the
#'   cellUMI's reads, that sample is taken as the true source. The cellUMI
#'   is kept there and removed from every other sample.
#' * Otherwise, including when the top read count is tied, the source is
#'   ambiguous and the cellUMI is removed from every sample.
#'
#' @param contaminants A data.frame as returned by [identifyContaminants()],
#'   with columns `cell_umi`, `sample` and `n_reads`.
#' @param contamination_threshold A number between 0 and 1. The minimum
#'   fraction of a cellUMI's reads that the dominant sample must hold to keep
#'   it. Defaults to 0.8.
#'
#' @return A [data.table::data.table] with one row per cellUMI and sample it
#'   should be removed from. Columns: `sample`, `cell_umi`, `source_sample`
#'   (the sample the cellUMI was kept in, or `NA` when it was removed
#'   everywhere) and `frac` (the removed sample's share of the reads).
#'
#' @seealso [identifyContaminants()], [getReadsToRemove()]
#' @export
#' @examples
#' contaminants <- data.frame(
#'     cell_umi = c("BC1_U1", "BC1_U1", "BC2_U2", "BC2_U2"),
#'     sample = c("S1", "S2", "S1", "S2"),
#'     n_reads = c(9, 1, 3, 4)
#' )
#' # BC1_U1 is kept in S1; BC2_U2 is ambiguous and removed from both
#' resolveContaminants(contaminants, contamination_threshold = 0.8)
resolveContaminants <- function(contaminants, contamination_threshold = 0.8) {
    .checkThreshold(contamination_threshold)
    .checkCols(contaminants, c("cell_umi", "sample", "n_reads"),
               "contaminants")
    if (nrow(contaminants) == 0) {
        return(.emptyRemovals())
    }
    dt <- as.data.table(contaminants)[, .(cell_umi, sample, n_reads)]
    dt[, `:=`(total_reads = sum(n_reads), n_max = max(n_reads)),
       by = cell_umi]
    dt[, frac := n_reads / total_reads]
    dt[, is_max := n_reads == n_max]
    dt[, kept := sum(is_max) == 1 & n_max / total_reads >=
           contamination_threshold, by = cell_umi]
    dt[, source_sample := if (kept[1]) sample[is_max] else NA_character_,
       by = cell_umi]
    out <- dt[!(kept & is_max), .(sample, cell_umi, source_sample, frac)]
    setorder(out, cell_umi, sample)
    out[]
}
