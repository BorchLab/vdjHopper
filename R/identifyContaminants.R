#' Identify cellUMIs shared between samples
#'
#' @description
#' A *cellUMI* is a cell barcode plus a UMI. Cell barcodes and UMIs are drawn
#' independently in each library, so the same cellUMI showing up in two
#' multiplexed samples almost always means barcode hopping. This function
#' finds every such cellUMI and reports how its reads are split across
#' samples.
#'
#' @param cell_umi_data A data.frame as returned by [extractCellUMIs()], with
#'   columns `cell_barcode`, `umi_seq` and `sample`.
#'
#' @return A [data.table::data.table] in long format, with one row per
#'   contaminated cellUMI and sample, and columns:
#' \describe{
#'   \item{`cell_umi`}{`<cell_barcode>_<umi_seq>`.}
#'   \item{`cell_barcode`, `umi_seq`, `sample`}{Identifiers.}
#'   \item{`n_reads`}{Reads for this cellUMI in this sample.}
#'   \item{`n_samples`}{Number of samples containing the cellUMI.}
#'   \item{`total_reads`}{Reads for the cellUMI across all samples.}
#'   \item{`frac`}{`n_reads / total_reads`.}
#'   \item{`sample_counts`}{A readable summary, e.g. `"S1=10:S2=1"`.}
#' }
#' A table with zero rows and the same columns is returned when nothing is
#' shared.
#'
#' @seealso [resolveContaminants()]
#' @export
#' @examples
#' cell_umis <- data.frame(
#'     read_id = paste0("r", 1:6),
#'     cell_barcode = "AAACCTGAGT-1",
#'     umi_seq = c("CCT", "CCT", "CCT", "CCT", "CCT", "GGA"),
#'     sample = c("S1", "S1", "S1", "S1", "S2", "S2")
#' )
#' identifyContaminants(cell_umis)
identifyContaminants <- function(cell_umi_data) {
    .checkCols(cell_umi_data, c("cell_barcode", "umi_seq", "sample"),
               "cell_umi_data")
    dt <- as.data.table(cell_umi_data)[, .(cell_barcode, umi_seq, sample)]
    counts <- dt[, .(n_reads = .N), by = .(cell_barcode, umi_seq, sample)]
    counts[, n_samples := .N, by = .(cell_barcode, umi_seq)]
    shared <- counts[n_samples > 1]
    if (nrow(shared) == 0) {
        return(.emptyContaminants())
    }
    shared[, cell_umi := paste(cell_barcode, umi_seq, sep = "_")]
    shared[, total_reads := sum(n_reads), by = cell_umi]
    shared[, frac := n_reads / total_reads]
    setorder(shared, cell_umi, -n_reads, sample)
    shared[, sample_counts := paste(paste(sample, n_reads, sep = "="),
                                    collapse = ":"), by = cell_umi]
    setcolorder(shared, names(.emptyContaminants()))
    shared[]
}
