#' Filter FASTQ files to remove contaminated reads
#'
#' This function takes a list of read IDs to remove and filters the
#' corresponding FASTQ files, writing new, cleaned FASTQ files.
#'
#' @param reads_to_remove A \code{data.table} as produced by
#'   \code{\link{get_reads_to_remove}}. It must contain the columns \code{sample}
#'   and \code{read_id}.
#' @param fastq_dir A string specifying the path to the directory containing the
#'   raw FASTQ files. This directory should contain one subdirectory for each
#'   sample, and each of those should contain the FASTQ files.
#' @param output_dir A string specifying the path to the directory where the
#'   cleaned FASTQ files will be written. The function will create subdirectories
#'   for each sample within this directory.
#'
#' @return This function does not return a value. It writes files to disk.
#'
#' @importFrom ShortRead readFastq writeFastq id
#' @importFrom data.table as.data.table
#' @export
#'
#' @examples
#' \dontrun{
#' # This is a placeholder for an example
#' # filter_fastqs(reads_to_remove_list, fastq_dir, output_dir)
#' }
filter_fastqs <- function(reads_to_remove, fastq_dir, output_dir) {

  # Input validation
  # ... (omitted for brevity, but would be included in a real package)

  # Ensure output directory exists
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }

  reads_to_remove_dt <- data.table::as.data.table(reads_to_remove)
  samples_with_contam <- unique(reads_to_remove_dt$sample)
  all_samples <- list.dirs(fastq_dir, recursive = FALSE, full.names = FALSE)

  for (sample_name in all_samples) {
    sample_fastq_dir <- file.path(fastq_dir, sample_name)
    sample_output_dir <- file.path(output_dir, sample_name)
    if (!dir.exists(sample_output_dir)) {
      dir.create(sample_output_dir)
    }

    fastq_files <- list.files(sample_fastq_dir, pattern = "\\.fastq\\.gz$", full.names = TRUE)

    if (sample_name %in% samples_with_contam) {
      # This sample has contamination, so we need to filter it
      message("Filtering sample: ", sample_name)

      reads_for_sample <- reads_to_remove_dt[sample == sample_name, read_id]

      for (fq_file in fastq_files) {
        message("  Processing file: ", basename(fq_file))
        fastq_data <- ShortRead::readFastq(fq_file)

        # Clean read IDs from the FASTQ file to match BAM IDs
        # Takes part before first space, removes leading '@'
        fastq_ids <- as.character(ShortRead::id(fastq_data))
        cleaned_fastq_ids <- sub(" .*", "", sub("^@", "", fastq_ids))

        # The filter: keep reads that are NOT in the removal list
        reads_to_keep_mask <- !(cleaned_fastq_ids %in% reads_for_sample)

        # Apply the filter
        filtered_fastq_data <- fastq_data[reads_to_keep_mask]

        # Write the new, cleaned FASTQ file
        output_fq_file <- file.path(sample_output_dir, basename(fq_file))
        ShortRead::writeFastq(filtered_fastq_data, output_fq_file, compress = TRUE)
      }
    } else {
      # This sample is clean, just copy the files
      message("Copying clean sample: ", sample_name)
      for (fq_file in fastq_files) {
        output_fq_file <- file.path(sample_output_dir, basename(fq_file))
        file.copy(fq_file, output_fq_file)
      }
    }
  }
}
