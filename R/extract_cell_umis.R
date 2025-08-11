#' Extract Cell Barcodes and UMIs from 10x VDJ BAM files
#'
#' This function scans the `all_contig.bam` files from the output of the 10x
#' Genomics Cell Ranger VDJ pipeline, and extracts the read name, cell barcode,
#' and UMI for each read.
#'
#' @param vdj_dir A string specifying the path to the top-level Cell Ranger VDJ
#'   output directory. This directory should contain one subdirectory for each
#'   sample.
#'
#' @return A \code{data.table} with four columns: \code{read_id},
#'   \code{cell_barcode}, \code{umi_seq}, and \code{sample}.
#'
#' @importFrom Rsamtools ScanBamParam scanBam
#' @importFrom data.table data.table rbindlist
#' @importFrom methods is
#' @export
#'
#' @examples
#' \dontrun{
#' # This is a placeholder for an example
#' # vdj_dir <- "/path/to/your/vdj/output"
#' # cell_umi_data <- extract_cell_umis(vdj_dir)
#' }
extract_cell_umis <- function(vdj_dir) {

  if (!is.character(vdj_dir) || length(vdj_dir) != 1) {
    stop("vdj_dir must be a single string.")
  }

  if (!dir.exists(vdj_dir)) {
    stop("The specified vdj_dir does not exist.")
  }

  sample_dirs <- list.dirs(vdj_dir, full.names = TRUE, recursive = FALSE)

  if (length(sample_dirs) == 0) {
    stop("No sample directories found in the specified vdj_dir.")
  }

  all_cell_umis <- lapply(sample_dirs, function(sdir) {
    sample_name <- basename(sdir)
    bam_file <- file.path(sdir, "outs", "all_contig.bam")

    if (!file.exists(bam_file)) {
      warning(paste("all_contig.bam not found for sample:", sample_name, ". Skipping."))
      return(NULL)
    }

    # Define what to extract from the BAM file
    param <- Rsamtools::ScanBamParam(
      what = "qname",
      tag = c("CB", "UB")
    )

    # Scan the BAM file
    bam_data <- Rsamtools::scanBam(bam_file, param = param)

    # The result is a list, we care about the first element
    bam_data <- bam_data[[1]]

    # The tags are in a nested list, which can be tricky.
    # If a read has no tag, it will be NULL.
    # We need to handle this to avoid errors.
    cell_barcodes <- sapply(bam_data$tag$CB, function(x) if (is.null(x)) NA else x)
    umi_seqs <- sapply(bam_data$tag$UB, function(x) if (is.null(x)) NA else x)


    dt <- data.table::data.table(
      read_id = bam_data$qname,
      cell_barcode = cell_barcodes,
      umi_seq = umi_seqs,
      sample = sample_name
    )

    # Remove rows where cell_barcode or umi_seq is missing
    dt <- dt[!is.na(cell_barcode) & !is.na(umi_seq)]

    return(dt)
  })

  # Combine the data.tables from all samples
  combined_dt <- data.table::rbindlist(all_cell_umis)

  return(combined_dt)
}
