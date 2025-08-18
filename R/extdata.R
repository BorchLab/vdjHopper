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
#' }
#'
#' @details
#' These files originate from the 10x Genomics NSCLC tumor TCR enrichment dataset
#' (Cell Ranger v2.2.0). They are distributed under the 10x Genomics CC BY 4.0 license.
#'
#' @source \url{https://www.10xgenomics.com/datasets/nsclc-tumor-tcr-enrichment-from-amplified-c-dna-1-standard-2-2-0}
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
"extdata"