#' Example Data Files in extdata
#'
#' The package includes example raw data files in the `inst/extdata/` directory,
#' accessible at runtime using [system.file()].
#'
#' Files included:
#' \describe{
#'   \item{all_contig_annotations.csv.gz}{Cell Ranger filtered contig annotations.
#'   Compressed CSV containing columns such as `barcode`, `chain`, `cdr3`,
#'   `v_gene`, `j_gene`.}
#'
#'   \item{all_contig.fasta.gz}{Representative TCR sequences in FASTA format.}
#'
#'   \item{all_contig.fastq.gz}{Subset of raw reads in FASTQ format,
#'   provided for demonstration only.}
#'   
#'   \item{all_contig_sampled.bam}{Aligned contig data in BAM format, provided for
#'   demonstration.}
#' }
#' }
#'
#' @details
#' These files originate from the 10x Genomics NSCLC tumor TCR enrichment dataset
#' (Cell Ranger v2.2.0). They are distributed under the 10x Genomics CC BY 4.0 license.
#'
#' @source \url{https://www.10xgenomics.com/datasets/nsclc-tumor-tcr-enrichment-from-amplified-c-dna-1-standard-2-2-0}
#' @name vdjHopper-extdata
#' @keywords internal
#' 
#' @examples
#' # Path to the contig CSV
#' contig_file <- system.file("extdata", "all_contig_annotations.csv.gz", package = "vdjHopper")
#' head(read.csv(contig_file))
#'
#' # Path to FASTA
#' fasta_file <- system.file("extdata", "all_contig.fasta.gz", package = "vdjHopper")
#' if (requireNamespace("Biostrings", quietly = TRUE)) {
#'   seqs <- Biostrings::readDNAStringSet(fasta_file)
#'   seqs[1:3]
#' }
#' 
#' # Path to FASTQ
#' fastq_file <- system.file("extdata", "all_contig.fastq.gz", package = "vdjHopper")
#' if (requireNamespace("Biostrings", quietly = TRUE)) {
#'   seqs <- Biostrings::readDNAStringSet(fastq_file)
#'   seqs[1:3]
#' }
#' 
#' #' bam_file_path <- system.file("extdata", "all_contig_sampled.bam", package = "vdjHopper")
#' if (requireNamespace("Rsamtools", quietly = TRUE)) {
#'   bf <- Rsamtools::BamFile(bam_file_path)
#' }
NULL


#' Load Example Data into a Temporary Directory
#'
#' This function sets up a temporary directory with the package's example
#' data, arranged in the structure expected by `run_decontamination_pipeline()`.
#' This is useful for running examples and tests.
#'
#' @param temp_dir The base temporary directory to create the structure in.
#'   If `NULL` (default), a new temporary directory will be created.
#' @return A list containing the paths to the `vdj_dir` and `fastq_dir`.
#' @export
#' @examples
#' # Set up the temporary data
#' temp_data_paths <- load_extdata()
#'
#' # List the contents to verify
#' list.files(temp_data_paths$vdj_dir, recursive = TRUE)
#' list.files(temp_data_paths$fastq_dir, recursive = TRUE)
#'
#' # Clean up the temporary directory
#' unlink(dirname(temp_data_paths$vdj_dir), recursive = TRUE)
load_extdata <- function(temp_dir = NULL) {
  if (is.null(temp_dir)) {
    temp_dir <- tempfile(pattern = "vdjHopper_example_")
  }
  dir.create(temp_dir, showWarnings = FALSE)
  
  # Define paths for the directory structure
  vdj_dir <- file.path(temp_dir, "vdj_data")
  fastq_dir <- file.path(temp_dir, "fastq_data")
  sample_dir_vdj <- file.path(vdj_dir, "sample1", "outs")
  sample_dir_fastq <- file.path(fastq_dir, "sample1")
  
  # Create the directories
  dir.create(sample_dir_vdj, recursive = TRUE)
  dir.create(sample_dir_fastq, recursive = TRUE)
  
  # Get paths to the package's example data files
  extdata_files <- list(
    annotations = system.file("extdata", "all_contig_annotations.csv.gz", package = "vdjHopper"),
    fasta = system.file("extdata", "all_contig.fasta.gz", package = "vdjHopper"),
    fastq = system.file("extdata", "all_contig.fastq.gz", package = "vdjHopper"),
    bam = system.file("extdata", "all_contig_sampled.bam", package = "vdjHopper")
  )
  
  # Copy files to the temporary locations
  file.copy(extdata_files$annotations, file.path(sample_dir_vdj, "all_contig_annotations.csv.gz"))
  file.copy(extdata_files$fasta, file.path(sample_dir_vdj, "all_contig.fasta.gz"))
  file.copy(extdata_files$fastq, file.path(sample_dir_fastq, "all_contig.fastq.gz"))
  file.copy(extdata_files$bam, file.path(sample_dir_vdj, "all_contig_sampled.bam"))
  
  # Return the top-level paths
  return(list(
    vdj_dir = vdj_dir,
    fastq_dir = fastq_dir
  ))
}