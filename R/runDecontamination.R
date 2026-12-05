#' Run the full barcode-hopping decontamination workflow
#'
#' @description
#' Runs every step in order:
#' 1. [extractCellUMIs()]: read cell barcodes, UMIs and contigs from the BAMs.
#' 2. [identifyContaminants()]: find cellUMIs shared between samples.
#' 3. [resolveContaminants()]: decide which samples each one is removed from.
#' 4. [getReadsToRemove()]: list the affected read names.
#' 5. [cleanContigs()]: update the 10x contig tables (when contigs are
#'    available).
#' 6. [filterFastqs()]: write cleaned FASTQs (only when `fastq_dir` is
#'    given).
#'
#' The result works with [summarizeContamination()], [hoppingMatrix()],
#' [getCellHopping()] and the plotting functions. Its `contigs` element can
#' be passed straight to [scRepertoire::combineTCR()].
#'
#' @inheritParams extractCellUMIs
#' @param contigs Contig annotations to clean (see [cleanContigs()]). If
#'   `NULL` and `input` is a Cell Ranger VDJ directory, the
#'   `<sample>/outs/filtered_contig_annotations.csv` files are used when they
#'   exist.
#' @param fastq_dir Optional directory of raw FASTQs, with one sub-directory
#'   per sample. When given, cleaned FASTQs are written to
#'   `<output_dir>/cleaned_fastqs/`.
#' @param output_dir Optional output directory. Cleaned contig tables are
#'   written to `<output_dir>/contigs/<sample>/`. It is required when
#'   `fastq_dir` is set.
#' @param contamination_threshold Passed to [resolveContaminants()].
#' @param min_umis Passed to [cleanContigs()].
#' @param verbose Whether to print progress messages.
#'
#' @return An object of class `vdjHopperResult`: a list with elements
#' \describe{
#'   \item{`cell_umi_counts`}{Reads per cellUMI and sample.}
#'   \item{`contaminants`}{Output of [identifyContaminants()].}
#'   \item{`removals`}{Output of [resolveContaminants()], plus
#'     `cell_barcode` and `n_reads`.}
#'   \item{`reads_to_remove`}{Output of [getReadsToRemove()].}
#'   \item{`contigs_raw`, `contigs`}{Contig tables before and after cleaning
#'     (named lists, or `NULL` when no contigs were available).}
#'   \item{`fastq`}{Summary from [filterFastqs()], or `NULL`.}
#'   \item{`parameters`}{The settings used.}
#' }
#'
#' @export
#' @examples
#' ex <- loadExampleData()
#' res <- runDecontamination(ex$vdj_dir)
#' res
#' summarizeContamination(res)
runDecontamination <- function(input, contigs = NULL, fastq_dir = NULL,
                               output_dir = NULL,
                               contamination_threshold = 0.8, min_umis = 1,
                               yield_size = 1e6,
                               BPPARAM = BiocParallel::SerialParam(),
                               verbose = TRUE) {
    .checkThreshold(contamination_threshold)
    if (!is.null(fastq_dir) && is.null(output_dir)) {
        stop("`output_dir` is required when `fastq_dir` is supplied.",
             call. = FALSE)
    }
    .msg(verbose, "Extracting cell barcodes and UMIs from BAM files...")
    cell_umis <- extractCellUMIs(input, yield_size = yield_size,
                                 BPPARAM = BPPARAM)
    .msg(verbose, "  ", nrow(cell_umis), " reads across ",
         uniqueN(cell_umis$sample), " samples.")

    .msg(verbose, "Identifying cellUMIs shared between samples...")
    contaminants <- identifyContaminants(cell_umis)
    .msg(verbose, "  ", uniqueN(contaminants$cell_umi),
         " shared cellUMIs.")

    .msg(verbose, "Resolving contaminants (threshold = ",
         contamination_threshold, ")...")
    removals <- resolveContaminants(contaminants, contamination_threshold)
    removals <- merge(removals,
                      contaminants[, .(sample, cell_umi, cell_barcode,
                                       n_reads)],
                      by = c("sample", "cell_umi"), all.x = TRUE, sort = TRUE)
    reads_to_remove <- getReadsToRemove(removals, cell_umis)
    .msg(verbose, "  removing ", nrow(removals), " cellUMI/sample pairs (",
         nrow(reads_to_remove), " reads).")

    cln <- .cleanStep(input, contigs, cell_umis, removals, min_umis,
                      output_dir, verbose)

    fastq <- NULL
    if (!is.null(fastq_dir)) {
        .msg(verbose, "Filtering FASTQ files...")
        fastq <- filterFastqs(reads_to_remove, fastq_dir,
                              file.path(output_dir, "cleaned_fastqs"),
                              yield_size = yield_size)
    }

    counts <- cell_umis[, .(n_reads = .N),
                        by = .(sample, cell_barcode, umi_seq)]
    structure(list(
        cell_umi_counts = counts,
        contaminants = contaminants,
        removals = removals,
        reads_to_remove = reads_to_remove,
        contigs_raw = cln$raw,
        contigs = cln$cleaned,
        fastq = fastq,
        parameters = list(contamination_threshold = contamination_threshold,
                          min_umis = min_umis,
                          samples = sort(unique(cell_umis$sample)))
    ), class = c("vdjHopperResult", "list"))
}

# Contig-cleaning step of runDecontamination()
.cleanStep <- function(input, contigs, cell_umis, removals, min_umis,
                       output_dir, verbose) {
    if (is.null(contigs) && is.character(input) && length(input) == 1 &&
        dir.exists(input)) {
        contigs <- tryCatch(.resolveContigs(input), error = function(e) NULL)
    }
    if (is.null(contigs)) return(list(raw = NULL, cleaned = NULL))
    .msg(verbose, "Cleaning contig annotations...")
    raw <- .resolveContigs(contigs)
    contig_out <- if (!is.null(output_dir)) file.path(output_dir, "contigs")
    cleaned <- cleanContigs(cell_umis, removals, raw, min_umis = min_umis,
                            output_dir = contig_out)
    n_drop <- sum(vapply(raw, nrow, integer(1))) -
        sum(vapply(cleaned, nrow, integer(1)))
    .msg(verbose, "  dropped ", n_drop, " contigs.")
    list(raw = raw, cleaned = cleaned)
}

#' @rdname runDecontamination
#' @param x A `vdjHopperResult`.
#' @param ... Ignored.
#' @export
print.vdjHopperResult <- function(x, ...) {
    p <- x$parameters
    cat("<vdjHopperResult>\n")
    cat("  samples:              ", paste(p$samples, collapse = ", "), "\n")
    cat("  threshold:            ", p$contamination_threshold, "\n")
    cat("  shared cellUMIs:      ", uniqueN(x$contaminants$cell_umi), "\n")
    cat("  removed cellUMI pairs:", nrow(x$removals), "\n")
    cat("  reads removed:        ", nrow(x$reads_to_remove), "\n")
    if (!is.null(x$contigs)) {
        before <- sum(vapply(x$contigs_raw, nrow, integer(1)))
        after <- sum(vapply(x$contigs, nrow, integer(1)))
        cat("  contigs:              ", before, "->", after, "\n")
    }
    invisible(x)
}
