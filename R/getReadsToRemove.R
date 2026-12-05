#' List the reads to remove from each sample
#'
#' @description
#' Converts the cellUMI-level decisions from [resolveContaminants()] into
#' read names, which [filterFastqs()] uses to clean raw FASTQ files.
#'
#' @param removals A data.frame as returned by [resolveContaminants()], with
#'   columns `sample` and `cell_umi`.
#' @param cell_umi_data A data.frame as returned by [extractCellUMIs()], with
#'   columns `read_id`, `cell_barcode`, `umi_seq` and `sample`.
#'
#' @return A [data.table::data.table] with columns `sample` and `read_id`,
#'   one row per read to remove.
#'
#' @seealso [filterFastqs()]
#' @export
#' @examples
#' cell_umis <- data.frame(
#'     read_id = paste0("r", 1:4),
#'     cell_barcode = "BC1",
#'     umi_seq = c("U1", "U1", "U1", "U2"),
#'     sample = c("S1", "S1", "S2", "S2")
#' )
#' removals <- data.frame(sample = "S2", cell_umi = "BC1_U1")
#' getReadsToRemove(removals, cell_umis)
getReadsToRemove <- function(removals, cell_umi_data) {
    .checkCols(removals, c("sample", "cell_umi"), "removals")
    .checkCols(cell_umi_data, c("read_id", "cell_barcode", "umi_seq", "sample"),
               "cell_umi_data")
    if (nrow(removals) == 0) {
        return(data.table(sample = character(), read_id = character()))
    }
    rm_dt <- unique(as.data.table(removals)[, .(sample, cell_umi)])
    reads <- as.data.table(cell_umi_data)[, .(sample, read_id, cell_barcode,
                                              umi_seq)]
    reads[, cell_umi := paste(cell_barcode, umi_seq, sep = "_")]
    out <- reads[rm_dt, on = .(sample, cell_umi), nomatch = NULL,
                 .(sample, read_id)]
    unique(out)
}
