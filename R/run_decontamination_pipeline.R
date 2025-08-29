#' Run the Full VDJ Decontamination Pipeline
#'
#' This is the main wrapper function that executes the entire VDJ decontamination
#' pipeline, from raw BAM and FASTQ files to cleaned FASTQ files.
#'
#' @param vdj_dir A string specifying the path to the top-level Cell Ranger VDJ
#'   output directory.
#' @param fastq_dir A string specifying the path to the directory containing the
#'   raw FASTQ files.
#' @param output_dir A string specifying the path to the directory where all
#'   output, including cleaned FASTQ files, will be written.
#' @param contamination_threshold A numeric value between 0 and 1 for the
#'   contamination threshold. Default is 0.8.
#' @param run_igblast A boolean indicating whether to run IgBLAST on the
#'  cleaned FASTQ files. Default is \code{FALSE}.
#' @param igblast_args A list of arguments to pass to the \code{runIgBlast}
#'   function. See \code{?runIgBlast} for details.
#' @param run_pairing A boolean indicating whether to run the chain pairing
#'  algorithm. Default is \code{FALSE}.
#' @param pairing_args A list of arguments to pass to the \code{pair_chains}
#'   function. See \code{?pair_chains} for details.
#' @param export_10x A boolean indicating whether to export a consolidated
#'   CSV file in a 10x-like format. Requires \code{run_pairing} to be
#'   \code{TRUE}. Default is \code{FALSE}.
#'
#' @return Invisibly returns \code{TRUE} if the pipeline completes successfully.
#' @export
#'
#' @examples
#' \dontrun{
#' # This is a placeholder for an example
#' # run_decontamination_pipeline(
#' #   vdj_dir = "/path/to/vdj_output",
#' #   fastq_dir = "/path/to/fastq_files",
#' #   output_dir = "/path/to/decontam_output"
#' # )
#' }
run_decontamination_pipeline <- function(vdj_dir, 
                                         fastq_dir, 
                                         output_dir, 
                                         contamination_threshold = 0.8,
                                         run_igblast = FALSE, 
                                         igblast_args = list(),
                                         run_pairing = FALSE, 
                                         pairing_args = list(),
                                         export_10x = FALSE) {

  # --- 1. Input Validation ---
  if (!dir.exists(vdj_dir)) stop("VDJ directory not found: ", vdj_dir)
  if (!dir.exists(fastq_dir)) stop("FASTQ directory not found: ", fastq_dir)
  if (!dir.exists(output_dir)) {
    message("Creating output directory: ", output_dir)
    dir.create(output_dir, recursive = TRUE)
  }

  # --- 2. Run Pipeline Steps ---
  message("Step 1: Extracting cell barcodes and UMIs from BAM files...")
  cell_umi_data <- extract_cell_umis(vdj_dir)
  message("  ...found ", nrow(cell_umi_data), " total reads with cell barcodes and UMIs.")

  message("\nStep 2: Identifying potentially contaminated cellUMIs...")
  contaminated_data <- identify_contaminants(cell_umi_data)
  message("  ...found ", nrow(contaminated_data), " potentially contaminated cellUMIs.")

  if (nrow(contaminated_data) == 0) {
    message("\nNo contamination found. Copying original FASTQ files to output directory.")
    cleaned_fastq_dir <- file.path(output_dir, "cleaned_fastqs")
    reads_to_remove <- data.table::data.table(sample = character(), read_id = character())
    filter_fastqs(reads_to_remove, fastq_dir, cleaned_fastq_dir)
    message("\nPipeline complete!")
    return(invisible(TRUE))
  }


  message("\nStep 3: Resolving contaminants with threshold ", contamination_threshold, "...")
  resolved_contaminants <- resolve_contaminants(contaminated_data, contamination_threshold)
  message("  ...identified cellUMIs to remove from ", uniqueN(resolved_contaminants$sample), " samples.")

  message("\nStep 4: Getting specific read IDs to remove...")
  reads_to_remove <- get_reads_to_remove(resolved_contaminants, cell_umi_data)
  message("  ...identified ", nrow(reads_to_remove), " total reads to remove.")

  message("\nStep 5: Filtering FASTQ files...")
  cleaned_fastq_dir <- file.path(output_dir, "cleaned_fastqs")
  filter_fastqs(reads_to_remove, fastq_dir, cleaned_fastq_dir)

  message("\nDecontamination complete! Cleaned FASTQ files are in: ", cleaned_fastq_dir)

  # --- 6. Optionally Run IgBLAST ---
  if (run_igblast) {
    message("\nStep 6: Running IgBLAST on cleaned FASTQ files...")
    if (!"igdata" %in% names(igblast_args)) {
      stop("`igblast_args` must contain a path to `igdata`.")
    }

    # Find all the cleaned FASTQ files
    cleaned_files <- list.files(cleaned_fastq_dir,
                                pattern = "\\.fastq$|\\.fq$|\\.fastq\\.gz$|\\.fq\\.gz$",
                                recursive = TRUE, full.names = TRUE)

    if (length(cleaned_files) == 0) {
      warning("No cleaned FASTQ files found to run IgBLAST on.")
    } else {
      for (fq_file in cleaned_files) {
        message("  -> Running IgBLAST on: ", basename(fq_file))
        igblast_args_final <- c(list(query_file = fq_file), igblast_args)
        do.call(runIgBlast, igblast_args_final)
      }
    }
    message("\nIgBLAST processing complete.")
  }

  # --- 7. Optionally Run Chain Pairing ---
  if (run_pairing) {
    if (!run_igblast) {
      stop("Chain pairing requires IgBLAST to be run first. Please set `run_igblast = TRUE`.")
    }
    if (igblast_args$output_format != "airr") {
        stop("Chain pairing requires IgBLAST output to be in AIRR format. Please set `output_format = 'airr'` in `igblast_args`.")
    }

    message("\nStep 7: Pairing chains...")

    # Find the IgBLAST output files
    igblast_files <- list.files(cleaned_fastq_dir,
                                pattern = "_igblast.tsv$", # Assumes AIRR format with .tsv extension
                                recursive = TRUE, full.names = TRUE)

    if (length(igblast_files) == 0) {
      warning("No IgBLAST output files found to run pairing on.")
    } else {
      all_paired_chains <- list()
      for (igblast_file in igblast_files) {
        message("  -> Pairing chains for: ", basename(igblast_file))
        pairing_args_final <- c(list(igblast_file = igblast_file), pairing_args)
        paired_chains <- do.call(pair_chains, pairing_args_final)
        all_paired_chains[[basename(igblast_file)]] <- paired_chains
      }

      # Combine and save the results
      final_paired_table <- rbindlist(all_paired_chains, idcol = "sample")
      output_file <- file.path(output_dir, "paired_chains.tsv")
      fwrite(final_paired_table, file = output_file, sep = "\t")
      message("  ...paired chain results written to: ", output_file)
    }
  }

  # --- 8. Optionally export to 10x format ---
  if (export_10x) {
    message("\nStep 8: Exporting to 10x format...")
    if (!run_pairing) {
      stop("`export_10x` requires chain pairing to be run first. Please set `run_pairing = TRUE`.")
    }

    paired_chains_file <- file.path(output_dir, "paired_chains.tsv")
    if (!file.exists(paired_chains_file)) {
      stop("Could not find paired chains file for export: ", paired_chains_file)
    }

    # Re-discover the IgBLAST files, as they are scoped inside the run_pairing block
    igblast_files <- list.files(cleaned_fastq_dir,
                                pattern = "_igblast.tsv$",
                                recursive = TRUE, full.names = TRUE)

    if (length(igblast_files) == 0) {
      warning("No IgBLAST output files found to export.")
    } else {
      # The export function needs all AIRR data at once to merge with clonotypes
      # So we combine all AIRR files into a temporary file to pass to it.
      message("  -> Combining AIRR data from all samples...")
      all_airr_data <- lapply(igblast_files, data.table::fread, na.strings = "")
      combined_airr_data <- data.table::rbindlist(all_airr_data, use.names = TRUE, fill = TRUE)

      temp_airr_file <- tempfile(fileext = ".tsv")
      data.table::fwrite(combined_airr_data, temp_airr_file, sep = "\t")
      on.exit(unlink(temp_airr_file), add = TRUE) # Ensure temp file is deleted

      output_10x_file <- file.path(output_dir, "consolidated_vdj.csv")

      message("  -> Calling export_to_10x_format...")
      export_to_10x_format(
        airr_file = temp_airr_file,
        paired_chains_file = paired_chains_file,
        output_file = output_10x_file
      )
    }
  }

  message("\nPipeline complete!")
  return(invisible(TRUE))
}
