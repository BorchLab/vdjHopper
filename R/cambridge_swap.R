This R script does the following:
  
  Defines the get_sample_with_highest_swap_fraction function which processes contamination data and identifies samples to keep based on a contamination threshold.
Defines the get_all_read_IDs_using_cellUMIs function which extracts read IDs for contaminated cell-UMIs.
Uses optparse to handle command-line arguments.
Prepares the results directory and validates its existence.
Reads the contamination results and applies the Cambridge analysis to identify samples to keep.
Extracts read IDs for contaminated cell-UMIs and writes the results to output files.


library(optparse)
library(dplyr)
library(purrr)
library(tidyr)

if (!requireNamespace("data.table", quietly = TRUE)) {
  install.packages("data.table")
}
library(data.table)

if (!requireNamespace("fs", quietly = TRUE)) {
  install.packages("fs")
}
library(fs)

# Function that takes a formatted string and returns samples with highest swap fraction
get_sample_with_highest_swap_fraction <- function(contam_str, CONTAM_THRESH) {
  sample_list <- strsplit(contam_str, ":")[[1]]
  sample_array <- sapply(sample_list, function(x) strsplit(x, "=")[[1]][1])
  info_array <- do.call(rbind, strsplit(sample_list, "="))
  
  sample_to_keep <- ""
  max_count <- 0
  sum_counts <- 0
  for (i in seq_along(info_array[, 2])) {
    s <- info_array[i, 1]
    c <- as.numeric(info_array[i, 2])
    sum_counts <- sum_counts + c
    if (c > max_count) {
      max_count <- c
      sample_to_keep <- s
    }
  }
  
  swap_frac <- max_count / sum_counts
  if (swap_frac >= CONTAM_THRESH) {
    sample_array <- sample_array[sample_array != sample_to_keep]
  }
  
  return(sample_array)
}

# Collects all Read IDs associated with a set of cell-UMIs for a given patient
get_all_read_IDs_using_cellUMIs <- function(cellumi_array, fh) {
  sample_df <- fread(fh)
  sample_df <- sample_df %>% mutate(cellumi = paste0(cell_barcode, "_", umi_seq))
  new_sample_df <- sample_df %>% column_to_rownames("cellumi")
  inBothIndex <- intersect(rownames(new_sample_df), cellumi_array)
  sample_df_sub <- new_sample_df[inBothIndex, , drop = FALSE]
  reads_to_rm_array <- unique(sample_df_sub$read)
  
  return(reads_to_rm_array)
}

# Command line options
option_list <- list(
  make_option(c("-i", "--input"), type = "character", default = FALSE, 
              help = "VDJ Decontamination Results Directory, Default = FALSE"),
  make_option(c("-t", "--thresh"), type = "double", default = 0.8, 
              help = "Rotia Contamination Threshold, Default = 0.8")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

if (opt$input == FALSE) {
  stop("Invalid Arguments! Must use [-i]. Use [-h] for help\n")
}

results_dir <- opt$input
CONTAM_THRESH <- opt$thresh

if (substr(results_dir, nchar(results_dir), nchar(results_dir)) != "/") {
  results_dir <- paste0(results_dir, "/")
}
vdj_contam_results <- file.path(results_dir, "FLAGGED_contam_cellumi.VDJ.txt")
read_info_cellumi_dir <- file.path(results_dir, "CellUMI_files")

reads_to_rm_output_dir <- file.path(results_dir, "reads_to_remove")
if (!dir.exists(reads_to_rm_output_dir)) {
  dir.create(reads_to_rm_output_dir)
}

cat(">>> Cambridge analysis:\n")
start <- Sys.time()
results_dict <- list()

lines <- readLines(vdj_contam_results)
for (line in lines) {
  line <- substr(line, 1, nchar(line) - 1)
  cellumi <- strsplit(line, "\t")[[1]][1]
  contam_str <- strsplit(line, "\t")[[1]][2]
  sample_rm_array <- get_sample_with_highest_swap_fraction(contam_str, CONTAM_THRESH)
  
  for (sample in sample_rm_array) {
    if (is.null(results_dict[[sample]])) {
      results_dict[[sample]] <- list()
    }
    if (is.null(results_dict[[sample]][[cellumi]])) {
      results_dict[[sample]][[cellumi]] <- 0
    }
    results_dict[[sample]][[cellumi]] <- results_dict[[sample]][[cellumi]] + 1
  }
}
end <- Sys.time()
cat("Time (min) = ", difftime(end, start, units = "mins"), "\n")

cat(">>> Extract read IDs that make up each contaminated cell-UMI:\n")

for (sample in names(results_dict)) {
  cat("PROCESSING:\t", sample, "\n")
  start <- Sys.time()
  
  read_to_rm_fh <- file.path(reads_to_rm_output_dir, paste0(sample, ".txt"))
  cellumi_array <- names(results_dict[[sample]])
  fh_read_info <- file.path(read_info_cellumi_dir, paste0(sample, ".csv"))
  
  read_id_array <- get_all_read_IDs_using_cellUMIs(cellumi_array, fh_read_info)
  writeLines(read_id_array, read_to_rm_fh)
  
  end <- Sys.time()
  cat("Time (min) = ", difftime(end, start, units = "mins"), "\n")
}
