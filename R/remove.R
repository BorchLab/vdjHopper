#This R script does the following:
  
#Defines the remove_contam_reads_from_vdj_fastq function which processes and cleans VDJ FASTQ files by removing contaminated reads.
#Uses optparse to handle command-line arguments.
#Prepares the results directory and validates its existence.
#Creates dictionaries of target samples and their corresponding FASTQ directories.
#Creates a list of files with contaminated reads and their corresponding FASTQ directories.
#Performs a sanity check to ensure all samples are accounted for.
#Removes contaminated reads from raw FASTQs using multi-threading with mclapply.

library(optparse)
library(parallel)
library(fs)

# Function to remove contaminated reads from VDJ FASTQ files
remove_contam_reads_from_vdj_fastq <- function(fh_tup) {
  sample <- fh_tup[[1]]
  fh <- fh_tup[[2]]
  fastq_dir <- fh_tup[[3]]
  results_dir <- fh_tup[[4]]
  
  master_results_dir <- file.path(results_dir, "All_cleaned_vdj_fastqs")
  sample_results_dir <- file.path(master_results_dir, sample)
  removed_reads_dir <- file.path(results_dir, "removed_reads")
  decontam_script <- "fastq_cleaner.pl"
  
  if (!dir.exists(master_results_dir)) dir.create(master_results_dir, recursive = TRUE)
  if (!dir.exists(sample_results_dir)) dir.create(sample_results_dir, recursive = TRUE)
  if (!dir.exists(removed_reads_dir)) dir.create(removed_reads_dir, recursive = TRUE)
  
  cat(">>> Processing:\t", sample, "\n")
  
  filenames <- dir_ls(fastq_dir, recurse = TRUE)
  for (file in filenames) {
    output_file_gz <- file.path(sample_results_dir, basename(file))
    if (file_exists(output_file_gz)) next
    
    fastq_fh <- file
    
    cat("\tDecontaminating =>\t", basename(file), "\n")
    system2(decontam_script, args = c(fastq_fh, fh, sample_results_dir, removed_reads_dir))
  }
}

# Command line options
option_list <- list(
  make_option(c("-i", "--input"), type = "character", default = FALSE, 
              help = "Input Cellranger VDJ Results Directory, Default = FALSE"),
  make_option(c("-f", "--fastq"), type = "character", default = FALSE, 
              help = "Input Raw FASTQ Directory, Default = FALSE"),
  make_option(c("-o", "--output"), type = "character", default = "./results", 
              help = "Output Directory, Default = ./results"),
  make_option(c("-t", "--threads"), type = "integer", default = 1, 
              help = "Thread count, Default = 1")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

if (opt$input == FALSE || opt$fastq == FALSE) {
  stop("Invalid Arguments! Must use [-i,-f], option [-o] recommended. Use [-h] for help\n")
}

input_vdj_dir <- opt$input
sc_vdj_fastq_dir <- opt$fastq
results_dir <- opt$output
THREADS <- opt$threads

if (substr(results_dir, nchar(results_dir), nchar(results_dir)) != "/") {
  results_dir <- paste0(results_dir, "/")
}

contam_reads_dir <- file.path(results_dir, "reads_to_remove")
samples_already_cleaned <- file.path(results_dir, "samples_already_clean_pre_decontam.txt")

# Create dictionary of all samples needed for the analysis
target_samples <- dir_ls(input_vdj_dir, recurse = TRUE, type = "directory")
target_samples_hash <- set_names(rep(1, length(target_samples)), basename(target_samples))

# Create dictionary of sample -> cellranger results directory
sample_fastq_dir_hash <- list()
dir_samples <- dir_ls(sc_vdj_fastq_dir, recurse = TRUE, type = "directory")

for (sample in dir_samples) {
  sample_name <- basename(sample)
  if (sample_name %in% names(target_samples_hash)) {
    sample_fastq_dir_hash[[sample_name]] <- sample
  }
}

# Create list of files with contaminated reads and their corresponding FASTQ directories
sample_file_list <- dir_ls(contam_reads_dir, recurse = TRUE)
fh_list <- map_chr(sample_file_list, identity)
fh_list_tuple <- list()

for (fh in fh_list) {
  filename <- basename(fh)
  sample <- strsplit(filename, "\\.")[[1]][1]
  fastq_dir <- sample_fastq_dir_hash[[sample]]
  fh_list_tuple <- append(fh_list_tuple, list(list(sample, fh, fastq_dir, results_dir)))
}

# Sanity check: make sure you have accounted for every sample correctly
clean_samples <- c()
final_sample_list <- map_chr(fh_list_tuple, ~ .[[1]])
for (sample in names(target_samples_hash)) {
  if (!(sample %in% final_sample_list)) {
    clean_samples <- c(clean_samples, sample)
  }
}

writeLines(clean_samples, samples_already_cleaned)

# Remove contaminated reads from raw FASTQs
mclapply(fh_list_tuple, remove_contam_reads_from_vdj_fastq, mc.cores = THREADS)

cat("\n>>> DONE! <<<\n")

