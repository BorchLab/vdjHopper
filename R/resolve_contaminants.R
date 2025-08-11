#' Resolve Contaminated CellUMIs
#'
#' This function implements the "Cambridge Method" from the original Python
#' pipeline. For each potentially contaminated cellUMI, it decides which
#' sample (if any) is the true source based on a read count threshold.
#'
#' @param contaminated_data A \code{data.table} as produced by
#'   \code{\link{identify_contaminants}}. It must contain the columns
#'   \code{cell_umi} and \code{sample_counts}.
#' @param contamination_threshold A numeric value between 0 and 1. If the
#'   proportion of reads for a cellUMI in a single sample is above this
#'   threshold, the cellUMI is kept only in that sample. Otherwise, it's
#'   removed from all samples where it's found. Default is 0.8.
#'
#' @return A \code{data.table} with two columns: \code{sample} and
#'   \code{cell_umi}. Each row indicates that a specific cellUMI should be
#'   removed from a specific sample.
#'
#' @importFrom data.table as.data.table
#' @export
#'
#' @examples
#' \dontrun{
#' # This is a placeholder for an example
#' # contaminated_cell_umis <- identify_contaminants(cell_umi_data)
#' # reads_to_remove <- resolve_contaminants(contaminated_cell_umis)
#' }
resolve_contaminants <- function(contaminated_data, contamination_threshold = 0.8) {

  # Input validation
  if (!is.data.frame(contaminated_data)) {
    stop("contaminated_data must be a data.frame or data.table.")
  }
  if (nrow(contaminated_data) == 0) {
      return(data.table::data.table(sample = character(), cell_umi = character()))
  }
  required_cols <- c("cell_umi", "sample_counts")
  if (!all(required_cols %in% colnames(contaminated_data))) {
    stop(paste("contaminated_data must contain the columns:", paste(required_cols, collapse = ", ")))
  }
  if (!is.numeric(contamination_threshold) || contamination_threshold < 0 || contamination_threshold > 1) {
    stop("contamination_threshold must be a number between 0 and 1.")
  }

  dt <- data.table::as.data.table(contaminated_data)

  # This is a bit complex, so we'll process it row by row.
  # This could be slow for very large datasets, but is easier to understand.
  # A data.table approach would be faster but more complex to write.
  results_list <- lapply(seq_len(nrow(dt)), function(i) {
    row <- dt[i, ]
    cell_umi <- row$cell_umi
    sample_counts_str <- row$sample_counts

    # Parse the sample_counts string
    parts <- strsplit(sample_counts_str, ":")[[1]]
    sample_info <- strsplit(parts, "=")

    samples <- sapply(sample_info, `[`, 1)
    counts <- as.numeric(sapply(sample_info, `[`, 2))

    total_counts <- sum(counts)
    max_count <- max(counts)
    sample_to_keep <- samples[which.max(counts)]
    swap_fraction <- max_count / total_counts

    samples_to_remove <- character(0)
    if (swap_fraction >= contamination_threshold) {
      # Keep the cell_umi in the sample with the highest count, remove from others
      samples_to_remove <- samples[samples != sample_to_keep]
    } else {
      # Remove the cell_umi from all samples
      samples_to_remove <- samples
    }

    if (length(samples_to_remove) > 0) {
      return(data.table::data.table(
        sample = samples_to_remove,
        cell_umi = cell_umi
      ))
    } else {
      return(NULL)
    }
  })

  # Combine the results into a single data.table
  reads_to_remove <- data.table::rbindlist(results_list)

  return(reads_to_remove)
}
