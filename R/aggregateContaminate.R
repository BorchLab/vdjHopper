#This R script does the following:
  
#  Defines the aggregate_contaminated_cells function which processes the VDJ decontamination results and identifies contaminated cell barcodes and UMIs.
#Uses optparse to handle command-line arguments.
#Prepares the results directory and validates its existence.
#Lists all CSV files in the input directory and processes each file to extract and count unique cellumi values.
#Aggregates contamination data and writes the results to an output file.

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

# AutoVivification function equivalent in R
AutoVivification <- function() {
  list()
}

aggregateContaminate <- function(output.dir) {
  if (substr(output.dir, nchar(output.dir), nchar(output.dir)) != "/") {
    output.dir <- paste0(output.dir, "/")
  }
  vdj_cellumi_dir <- file.path(output.dir, "CellUMI_files")
  if (!dir.exists(vdj_cellumi_dir)) {
    stop("\nCellUMI_files sub-directory does not exist\n")
  }
  results_contam_cells_fh <- file.path(output.dir, "FLAGGED_contam_cellumi.VDJ.txt")
  
  cell_hash <- AutoVivification()
  
  filenames <- dir_ls(vdj_cellumi_dir, recurse = TRUE, regexp = "\\.csv$")
  
  for (file in filenames) {
    sample <- basename(file)
    sample <- sub("\\..*", "", sample)
    cat(">> PROCESSING:\t", sample, "\t", file, "\n")
    start <- Sys.time()
    
    sample_df <- fread(file)
    sample_df[, cellumi := paste0(cell_barcode, '_', umi_seq)]
    cellumi_array <- sample_df[, .N, by = cellumi]
    
    for (i in seq_len(nrow(cellumi_array))) {
      cellumi <- cellumi_array[i, cellumi]
      count <- cellumi_array[i, N]
      if (is.null(cell_hash[[cellumi]])) {
        cell_hash[[cellumi]] <- list()
      }
      if (is.null(cell_hash[[cellumi]][[sample]])) {
        cell_hash[[cellumi]][[sample]] <- 0
      }
      cell_hash[[cellumi]][[sample]] <- cell_hash[[cellumi]][[sample]] + count
    }
    end <- Sys.time()
    cat("Time (min) = ", difftime(end, start, units = "mins"), "\n")
  }
  
  cat("\n>> Aggregate all contamination and write to output file\n")
  OUT <- file(results_contam_cells_fh, "w")
  
  for (cellumi in names(cell_hash)) {
    count <- 0
    sample_str <- ""
    for (sample in names(cell_hash[[cellumi]])) {
      count <- count + 1
      read_count <- cell_hash[[cellumi]][[sample]]
      sample_str <- paste0(sample_str, sample, '=', read_count, ':')
    }
    sample_str <- substr(sample_str, 1, nchar(sample_str) - 1)
    entry <- sprintf("%s\t%s\n", cellumi, sample_str)
    if (count > 1) {
      writeLines(entry, OUT)
    }
  }
  
  close(OUT)
}

# Command line options
option_list <- list(
  make_option(c("-i", "--input"), type = "character", default = FALSE, 
              help = "VDJ Decontamination Results Directory, Default = FALSE")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

if (opt$input == FALSE) {
  stop("Invalid Arguments! Must use [-i]. Use [-h] for help\n")
}

output.dir <- opt$input

aggregate_contaminated_cells(output.dir)
