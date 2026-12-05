.checkResult <- function(x) {
    if (!inherits(x, "vdjHopperResult")) {
        stop("`x` must be the output of runDecontamination().", call. = FALSE)
    }
    invisible(TRUE)
}

#' Summarize barcode-hopping contamination per sample
#'
#' @param x A `vdjHopperResult` from [runDecontamination()].
#'
#' @return A data.frame with one row per sample and columns:
#' \describe{
#'   \item{`n_reads`, `n_cell_umis`}{Reads and cellUMIs in the BAM.}
#'   \item{`n_shared_cell_umis`}{cellUMIs also seen in another sample.}
#'   \item{`n_removed_cell_umis`, `n_reads_removed`, `pct_reads_removed`}{What
#'     was removed from this sample.}
#'   \item{`n_contigs`, `n_contigs_removed`}{Contigs before cleaning, and how
#'     many were dropped (`NA` without contig tables).}
#'   \item{`n_cells`, `n_cells_lost`}{Cell barcodes before cleaning, and how
#'     many lost every contig (`NA` without contig tables).}
#' }
#' @seealso [hoppingMatrix()], [plotContaminationSummary()]
#' @export
#' @examples
#' ex <- loadExampleData()
#' res <- runDecontamination(ex$vdj_dir, verbose = FALSE)
#' summarizeContamination(res)
summarizeContamination <- function(x) {
    .checkResult(x)
    smp <- data.table(sample = x$parameters$samples)
    base <- x$cell_umi_counts[, .(n_reads = sum(n_reads), n_cell_umis = .N),
                              by = sample]
    shared <- x$contaminants[, .(n_shared_cell_umis = .N), by = sample]
    rem <- x$removals[, .(n_removed_cell_umis = .N,
                          n_reads_removed = sum(n_reads, na.rm = TRUE)),
                      by = sample]
    out <- Reduce(function(a, b) merge(a, b, by = "sample", all.x = TRUE),
                  list(smp, base, shared, rem))
    for (col in c("n_shared_cell_umis", "n_removed_cell_umis",
                  "n_reads_removed")) {
        set(out, which(is.na(out[[col]])), col, 0L)
    }
    out[, pct_reads_removed := round(100 * n_reads_removed / n_reads, 3)]
    ctg <- .contigCounts(x)
    out <- merge(out, ctg, by = "sample", all.x = TRUE)
    as.data.frame(out)
}

.contigCounts <- function(x) {
    samples <- x$parameters$samples
    if (is.null(x$contigs)) {
        return(data.table(sample = samples, n_contigs = NA_integer_,
                          n_contigs_removed = NA_integer_,
                          n_cells = NA_integer_, n_cells_lost = NA_integer_))
    }
    rbindlist(lapply(names(x$contigs_raw), function(s) {
        raw <- x$contigs_raw[[s]]
        cln <- x$contigs[[s]]
        bc_raw <- unique(.contigBarcodes(raw))
        bc_cln <- unique(.contigBarcodes(cln))
        data.table(sample = s, n_contigs = nrow(raw),
                   n_contigs_removed = nrow(raw) - nrow(cln),
                   n_cells = length(bc_raw),
                   n_cells_lost = length(setdiff(bc_raw, bc_cln)))
    }))
}

.contigBarcodes <- function(df) {
    if ("barcode" %in% colnames(df)) {
        as.character(df$barcode)
    } else {
        .barcodeFromContig(df$contig_id)
    }
}

#' Sample-to-sample barcode-hopping matrix
#'
#' @description
#' Counts hopped cellUMIs (or reads) by the sample they came from (the
#' sample that kept the cellUMI) and the sample they hopped into (the sample
#' they were removed from). Ambiguous cellUMIs, which were removed from every
#' sample, have no known source and are not counted.
#'
#' @param x A `vdjHopperResult` from [runDecontamination()].
#' @param value Count `"cell_umis"` (default) or `"reads"`.
#'
#' @return A square integer matrix with source samples as rows and recipient
#'   samples as columns.
#' @seealso [plotHoppingMatrix()]
#' @export
#' @examples
#' ex <- loadExampleData()
#' res <- runDecontamination(ex$vdj_dir, verbose = FALSE)
#' hoppingMatrix(res)
hoppingMatrix <- function(x, value = c("cell_umis", "reads")) {
    .checkResult(x)
    value <- match.arg(value)
    samples <- x$parameters$samples
    m <- matrix(0L, length(samples), length(samples),
                dimnames = list(source = samples, recipient = samples))
    hop <- x$removals[!is.na(source_sample)]
    if (nrow(hop) == 0) return(m)
    agg <- if (value == "cell_umis") {
        hop[, .(value = .N), by = .(source_sample, sample)]
    } else {
        hop[, .(value = sum(n_reads, na.rm = TRUE)),
            by = .(source_sample, sample)]
    }
    m[cbind(agg$source_sample, agg$sample)] <- as.integer(agg$value)
    m
}

#' Per-cell barcode-hopping metadata
#'
#' @description
#' Reports, for each cell, how much of its V(D)J signal was removed as
#' barcode hopping. Rows are keyed `<sample>_<barcode>`, the same key
#' [scRepertoire::combineTCR()] and [scRepertoire::combineExpression()] use,
#' so the table can be joined to a Seurat object
#' (`Seurat::AddMetaData(obj, getCellHopping(res))`) or to the `colData()`
#' of a `SingleCellExperiment`.
#'
#' @param x A `vdjHopperResult` from [runDecontamination()].
#'
#' @return A data.frame with row names `<sample>_<barcode>` and columns
#'   `barcode` (the same key), `sample`, `cell_barcode`, `n_umis`,
#'   `n_umis_removed`, `frac_removed`, `n_contigs`, `n_contigs_removed` and
#'   `all_contigs_removed` (`TRUE` for phantom cells made entirely of hopped
#'   reads). Cells are taken from the raw contig tables when available, and
#'   from the BAM otherwise.
#' @seealso [cleanContigs()]
#' @export
#' @examples
#' ex <- loadExampleData()
#' res <- runDecontamination(ex$vdj_dir, verbose = FALSE)
#' hop <- getCellHopping(res)
#' head(hop[order(-hop$frac_removed), ])
getCellHopping <- function(x) {
    .checkResult(x)
    umi <- x$cell_umi_counts[, .(n_umis = .N), by = .(sample, cell_barcode)]
    rem <- x$removals[, .(n_umis_removed = .N), by = .(sample, cell_barcode)]
    if (!is.null(x$contigs_raw)) {
        ctg <- rbindlist(lapply(names(x$contigs_raw), function(s) {
            raw <- data.table(cell_barcode = .contigBarcodes(
                x$contigs_raw[[s]]))[, .(n_contigs = .N), by = cell_barcode]
            cln <- data.table(cell_barcode = .contigBarcodes(
                x$contigs[[s]]))[, .(n_left = .N), by = cell_barcode]
            raw <- merge(raw, cln, by = "cell_barcode", all.x = TRUE)
            raw[is.na(n_left), n_left := 0L]
            raw[, .(sample = s, cell_barcode, n_contigs,
                    n_contigs_removed = n_contigs - n_left)]
        }))
        cells <- merge(ctg, umi, by = c("sample", "cell_barcode"),
                       all.x = TRUE)
    } else {
        cells <- copy(umi)
        cells[, `:=`(n_contigs = NA_integer_, n_contigs_removed = NA_integer_)]
    }
    cells <- merge(cells, rem, by = c("sample", "cell_barcode"), all.x = TRUE)
    cells[is.na(n_umis), n_umis := 0L]
    cells[is.na(n_umis_removed), n_umis_removed := 0L]
    cells[, frac_removed := ifelse(n_umis > 0, n_umis_removed / n_umis, NA)]
    cells[, all_contigs_removed := !is.na(n_contigs) & n_contigs > 0 &
              n_contigs_removed == n_contigs]
    cells[, barcode := paste0(sample, "_", cell_barcode)]
    setcolorder(cells, c("barcode", "sample", "cell_barcode", "n_umis",
                         "n_umis_removed", "frac_removed", "n_contigs",
                         "n_contigs_removed", "all_contigs_removed"))
    setorder(cells, sample, cell_barcode)
    out <- as.data.frame(cells)
    rownames(out) <- out$barcode
    out
}
