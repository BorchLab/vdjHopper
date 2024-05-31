#This R script does the following:
  
#  Defines the extract_cellumi function which extracts cell barcodes and UMI sequences from BAM files.
#Uses optparse to handle command-line arguments.
#Prepares the results directory.
#Lists all BAM files in the input directory.
#Uses mclapply to parallelize the extract_cellumi function across multiple threads.

library(optparse)
library(Rsamtools)
library(parallel)

extractUMI <- function(bam = NULL, 
                       output.dir = NULL) {
  sample <- basename(dirname(dirname(bam)))
  sample_cellumi_fh <- file.path(output.dir, paste0(sample, ".csv"))
  
  cat("CREATING:\t", sample_cellumi_fh, "\n")
  
  OUT <- file(sample_cellumi_fh, "w")
  writeLines("read,cell_barcode,umi_seq", OUT)
  
  param <- ScanBamParam(what = c("qname", "tag"))
  samfile <- scanBam(bam, param = param)[[1]]
  
  for (i in seq_along(samfile$qname)) {
    read_id <- samfile$qname[i]
    tags <- samfile$tag[[i]]
    cell_barcode <- ifelse("CB" %in% names(tags), tags[["CB"]], "")
    umi <- ifelse("UB" %in% names(tags), tags[["UB"]], "")
    entry <- sprintf("%s,%s,%s\n", read_id, cell_barcode, umi)
    writeLines(entry, OUT)
  }
  
  close(OUT)
}

# Command line options
option_list <- list(
  make_option(c("-i", "--input"), type = "character", default = FALSE, 
              help = "Input Cellranger VDJ Results Directory, Default = FALSE"),
  make_option(c("-o", "--output"), type = "character", default = "./results", 
              help = "Output Directory, Default = ./results"),
  make_option(c("-t", "--threads"), type = "integer", default = 1, 
              help = "Thread count, Default = 1")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

if (opt$input == FALSE) {
  stop("Invalid Arguments! Must use [-i], option [-o] recommended. Use [-h] for help\n")
}

input_vdj_dir <- opt$input  # Cellranger VDJ output
output.dir <- opt$output  # Results directory hub
THREADS <- opt$threads  # Threads

# Create list of BAM files
bam_list <- list()
sample_hash <- list()

# Create nested Results Directory
if (substr(output.dir, nchar(output.dir), nchar(output.dir)) != "/") {
  output.dir <- paste0(output.dir, "/")
}
output.dir <- file.path(output.dir, "CellUMI_files")
if (!dir.exists(output.dir)) {
  dir.create(output.dir, recursive = TRUE)
}

dir_samples <- list.files(input_vdj_dir)
for (sample in dir_samples) {
  bam_file <- file.path(input_vdj_dir, sample, "outs", "all_contig.bam")
  sample_hash[[sample]] <- bam_file
  bam_list <- append(bam_list, list(list(bam_file, output.dir)))
}

# Extract cell barcode UMI info from BAM files
mclapply(bam_list, function(x) extract_cellumi(x[[1]], x[[2]]), mc.cores = THREADS)