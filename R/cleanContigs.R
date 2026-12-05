#' Remove hopped UMIs from 10x contig annotations
#'
#' @description
#' Applies the removals from [resolveContaminants()] directly to Cell Ranger
#' contig tables (`filtered_contig_annotations.csv`), so Cell Ranger does not
#' have to be rerun. For each contig, the removed UMIs and reads are
#' subtracted from Cell Ranger's own `umis` and `reads` counts. A contig is
#' dropped when removal takes it below `min_umis`. A cell whose contigs are
#' all dropped (a "phantom" cell made entirely of hopped reads) disappears
#' from the output.
#'
#' The output is in 10x format and can be passed straight to
#' [scRepertoire::combineTCR()] or [scRepertoire::combineBCR()]. If
#' `output_dir` is set, it is also written to disk for
#' [scRepertoire::loadContigs()].
#'
#' @param cell_umi_data A data.frame as returned by [extractCellUMIs()]. It
#'   must include `contig_id`.
#' @param removals A data.frame as returned by [resolveContaminants()].
#' @param contigs Contig annotations to clean. One of:
#'   * a named list of data.frames or file paths (names are sample names);
#'   * a named character vector of `filtered_contig_annotations.csv` paths;
#'   * a Cell Ranger VDJ directory with
#'     `<sample>/outs/filtered_contig_annotations.csv`.
#' @param min_umis Contigs that lose UMIs and end up with fewer than
#'   `min_umis` UMIs are dropped. Defaults to 1.
#' @param output_dir Optional directory. When set, each cleaned table is
#'   written to `<output_dir>/<sample>/filtered_contig_annotations.csv`.
#'
#' @return A named list of data.frames, one per sample, with the same columns
#'   as the input plus `vdjhopper_umis_removed`. `umis` and `reads` are
#'   updated.
#'
#' @seealso [runDecontamination()], [getCellHopping()]
#' @export
#' @examples
#' ex <- loadExampleData()
#' cell_umis <- extractCellUMIs(ex$bams)
#' removals <- resolveContaminants(identifyContaminants(cell_umis))
#' cleaned <- cleanContigs(cell_umis, removals, ex$contigs)
#' vapply(cleaned, nrow, integer(1))
#'
#' if (requireNamespace("scRepertoire", quietly = TRUE)) {
#'     combined <- scRepertoire::combineTCR(cleaned,
#'                                          samples = names(cleaned))
#' }
cleanContigs <- function(cell_umi_data, removals, contigs, min_umis = 1,
                         output_dir = NULL) {
    .checkCols(cell_umi_data,
               c("cell_barcode", "umi_seq", "sample", "contig_id"),
               "cell_umi_data")
    .checkCols(removals, c("sample", "cell_umi"), "removals")
    if (!is.numeric(min_umis) || length(min_umis) != 1 || min_umis < 0) {
        stop("`min_umis` must be a single non-negative number.", call. = FALSE)
    }
    contig_list <- .resolveContigs(contigs,
                                   samples = unique(cell_umi_data$sample))
    removed <- .removedPerContig(cell_umi_data, removals)
    out <- lapply(names(contig_list), function(s) {
        df <- contig_list[[s]]
        .checkCols(df, c("contig_id", "umis"), paste0("contigs[['", s, "']]"))
        .applyRemovals(df, removed[sample == s], min_umis)
    })
    names(out) <- names(contig_list)
    if (!is.null(output_dir)) {
        for (s in names(out)) {
            d <- file.path(output_dir, s)
            dir.create(d, recursive = TRUE, showWarnings = FALSE)
            utils::write.csv(out[[s]],
                             file.path(d, "filtered_contig_annotations.csv"),
                             row.names = FALSE, quote = FALSE, na = "")
        }
    }
    out
}

# Removed UMIs / reads per sample and contig
.removedPerContig <- function(cell_umi_data, removals) {
    empty <- data.table(sample = character(), contig_id = character(),
                        umis_removed = integer(), reads_removed = integer())
    if (nrow(removals) == 0) return(empty)
    reads <- as.data.table(cell_umi_data)[!is.na(contig_id),
                                          .(sample, contig_id, cell_barcode,
                                            umi_seq)]
    reads[, cell_umi := paste(cell_barcode, umi_seq, sep = "_")]
    rm_dt <- unique(as.data.table(removals)[, .(sample, cell_umi)])
    hit <- reads[rm_dt, on = .(sample, cell_umi), nomatch = NULL]
    if (nrow(hit) == 0) return(empty)
    hit[, .(umis_removed = uniqueN(umi_seq), reads_removed = .N),
        by = .(sample, contig_id)]
}

.applyRemovals <- function(df, removed, min_umis) {
    idx <- match(df$contig_id, removed$contig_id)
    u_rm <- removed$umis_removed[idx]
    u_rm[is.na(u_rm)] <- 0L
    r_rm <- removed$reads_removed[idx]
    r_rm[is.na(r_rm)] <- 0L
    df$umis <- pmax(as.numeric(df$umis) - u_rm, 0)
    if ("reads" %in% colnames(df)) {
        df$reads <- pmax(as.numeric(df$reads) - r_rm, 0)
    }
    df$vdjhopper_umis_removed <- u_rm
    drop <- u_rm > 0 & df$umis < min_umis
    df <- df[!drop, , drop = FALSE]
    rownames(df) <- NULL
    df
}
