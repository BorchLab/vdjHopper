#' Get Read IDs to Remove
#'
#' This function identifies the specific read IDs that need to be removed from
#' each sample based on the output of \code{\link{resolve_contaminants}}.
#'
#' @param resolved_contaminants A \code{data.table} as produced by
#'   \code{\link{resolve_contaminants}}. It must contain the columns
#'   \code{sample} and \code{cell_umi}.
#' @param cell_umi_data A \code{data.table} as produced by
#'   \code{\link{extract_cell_umis}}. It must contain the columns \code{read_id},
#'   \code{cell_barcode}, \code{umi_seq}, and \code{sample}.
#'
#' @return A \code{data.table} with two columns: \code{sample} and \code{read_id}.
#'   Each row represents a read that should be removed from a FASTQ file.
#'
#' @importFrom data.table as.data.table
#' @export
#'
#' @examples
#' \dontrun{
#' # This is a placeholder for an example
#' # reads_to_remove_list <- get_reads_to_remove(resolved_contaminants, cell_umi_data)
#' }
get_reads_to_remove <- function(resolved_contaminants, cell_umi_data) {

  # Input validation
  if (!is.data.frame(resolved_contaminants)) {
    stop("resolved_contaminants must be a data.frame or data.table.")
  }
  if (nrow(resolved_contaminants) == 0) {
      return(data.table::data.table(sample = character(), read_id = character()))
  }
  req_cols_res <- c("sample", "cell_umi")
  if (!all(req_cols_res %in% colnames(resolved_contaminants))) {
    stop(paste("resolved_contaminants must contain the columns:", paste(req_cols_res, collapse = ", ")))
  }

  if (!is.data.frame(cell_umi_data)) {
    stop("cell_umi_data must be a data.frame or data.table.")
  }
  req_cols_cell <- c("read_id", "cell_barcode", "umi_seq", "sample")
  if (!all(req_cols_cell %in% colnames(cell_umi_data))) {
    stop(paste("cell_umi_data must contain the columns:", paste(req_cols_cell, collapse = ", ")))
  }

  # Ensure tables are data.tables
  resolved_dt <- data.table::as.data.table(resolved_contaminants)
  cell_umi_dt <- data.table::as.data.table(cell_umi_data)

  # Create cell_umi column in the main data table
  cell_umi_dt[, cell_umi := paste(cell_barcode, umi_seq, sep = "_")]

  # Set keys for efficient joining
  data.table::setkey(resolved_dt, sample, cell_umi)
  data.table::setkey(cell_umi_dt, sample, cell_umi)

  # Join the tables to find the reads to remove
  # This performs an inner join, so only rows that match will be kept.
  reads_to_remove <- resolved_dt[cell_umi_dt, nomatch = 0]

  # Select the required columns
  reads_to_remove <- reads_to_remove[, .(sample, read_id)]

  return(reads_to_remove)
}
