#' Example data shipped with vdjHopper
#'
#' @description
#' `inst/extdata/` holds two kinds of files:
#'
#' * **Seed data** from the 10x Genomics NSCLC tumor TCR enrichment dataset
#'   (Cell Ranger 2.2.0, CC BY 4.0):
#'   - `all_contig_annotations.csv.gz`: Cell Ranger contig annotations.
#'   - `all_contig.fasta.gz`: the assembled contig sequences.
#' * **Synthetic multiplexed data** in `example/`, built from the seed by
#'   `inst/scripts/make-example-data.R`. There are three samples (`S1`, `S2`,
#'   `S3`), each with a Cell Ranger-style `outs/` directory:
#'   - `all_contig.bam` (+ `.bai`): simulated reads with `CB`/`UB` tags.
#'   - `filtered_contig_annotations.csv`: the 10x contig table.
#'   - `all_contig.fasta`: the contig sequences.
#'
#'   It also contains `fastq/<sample>/` with simulated R1/R2 reads, and
#'   `hopping_truth.csv` listing every injected barcode-hopping event with
#'   the expected outcome.
#'
#' The V(D)J calls, CDR3s and contig sequences are real. Read names, UMIs
#' and read counts are simulated, so that the barcode-hopping ground truth
#' is known.
#'
#' @source 10x Genomics, "NSCLC Tumor TCR Enrichment from Amplified cDNA"
#'   (Cell Ranger 2.2.0):
#' <https://www.10xgenomics.com/datasets/nsclc-tumor-tcr-enrichment-from-amplified-c-dna-1-standard-2-2-0>
#' @name vdjHopper-extdata
#' @keywords internal
#' @examples
#' ex_dir <- system.file("extdata", "example", package = "vdjHopper")
#' list.files(ex_dir, recursive = TRUE)
#' truth <- read.csv(file.path(ex_dir, "hopping_truth.csv"))
#' table(truth$type, truth$expected_removal)
NULL

#' Copy the synthetic example data to a temporary directory
#'
#' @description
#' Copies the three-sample synthetic dataset (see [vdjHopper-extdata]) into a
#' writable directory with the Cell Ranger VDJ layout that
#' [runDecontamination()] and [extractCellUMIs()] expect.
#'
#' @param dir Directory to copy the data into. Defaults to a new directory
#'   under [tempdir()].
#'
#' @return A list with elements:
#' \describe{
#'   \item{`vdj_dir`}{Directory with one `<sample>/outs/` folder per sample.}
#'   \item{`fastq_dir`}{Directory with one `<sample>/` folder of FASTQ files
#'     per sample.}
#'   \item{`bams`}{Named character vector of BAM paths.}
#'   \item{`contigs`}{Named character vector of
#'     `filtered_contig_annotations.csv` paths.}
#'   \item{`truth`}{A `data.frame` with the injected barcode-hopping events.}
#' }
#' @export
#' @examples
#' ex <- loadExampleData()
#' ex$bams
#' head(ex$truth)
loadExampleData <- function(dir = tempfile("vdjHopper_example_")) {
    src <- system.file("extdata", "example", package = "vdjHopper")
    if (!nzchar(src)) {
        stop("Example data not found in the vdjHopper installation.",
             call. = FALSE)
    }
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    vdj_dir <- file.path(dir, "vdj")
    dir.create(vdj_dir, showWarnings = FALSE)
    samples <- setdiff(list.dirs(src, full.names = FALSE, recursive = FALSE),
                       "fastq")
    for (s in samples) {
        file.copy(file.path(src, s), vdj_dir, recursive = TRUE)
    }
    file.copy(file.path(src, "fastq"), dir, recursive = TRUE)
    outs <- file.path(vdj_dir, samples, "outs")
    list(
        vdj_dir = vdj_dir,
        fastq_dir = file.path(dir, "fastq"),
        bams = stats::setNames(file.path(outs, "all_contig.bam"), samples),
        contigs = stats::setNames(
            file.path(outs, "filtered_contig_annotations.csv"), samples),
        truth = utils::read.csv(file.path(src, "hopping_truth.csv"))
    )
}
