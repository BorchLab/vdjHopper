#' Extract cell barcodes, UMIs and contigs from Cell Ranger VDJ BAM files
#'
#' @description
#' Reads the Cell Ranger VDJ `all_contig.bam` file of each sample and returns,
#' for each read, its cell barcode (`CB` tag), UMI (`UB` tag) and the contig it
#' aligned to. Secondary and supplementary alignments are skipped, and each
#' read name is reported once per sample, so read counts are not inflated by
#' multi-mapping or mate records.
#'
#' @param input One of:
#'   * a Cell Ranger VDJ directory containing one sub-directory per sample,
#'     each with `outs/all_contig.bam`;
#'   * a named character vector of BAM files (names are used as sample
#'     names);
#'   * an [Rsamtools::BamFileList].
#' @param yield_size Number of records read from a BAM at a time. Lower it to
#'   reduce memory use.
#' @param BPPARAM A [BiocParallel::BiocParallelParam] object used to process
#'   samples in parallel. Defaults to serial processing.
#'
#' @return A [data.table::data.table] with one row per read and columns
#'   `read_id`, `cell_barcode`, `umi_seq`, `contig_id` (`NA` for reads that
#'   did not align to a contig) and `sample`. Reads that lack a `CB` or `UB`
#'   tag are dropped.
#'
#' @seealso [identifyContaminants()], [runDecontamination()]
#' @export
#' @examples
#' ex <- loadExampleData()
#' cell_umis <- extractCellUMIs(ex$bams)
#' head(cell_umis)
#' table(cell_umis$sample)
extractCellUMIs <- function(input, yield_size = 1e6,
                            BPPARAM = BiocParallel::SerialParam()) {
    bams <- .resolveBams(input)
    res <- BiocParallel::bplapply(seq_along(bams), function(i) {
        .scanCellUMIs(bams[[i]], names(bams)[i], yield_size)
    }, BPPARAM = BPPARAM)
    rbindlist(res)
}

.scanCellUMIs <- function(bam, sample_name, yield_size) {
    param <- Rsamtools::ScanBamParam(
        what = c("qname", "rname"),
        tag = c("CB", "UB"),
        flag = Rsamtools::scanBamFlag(isSecondaryAlignment = FALSE,
                                      isSupplementaryAlignment = FALSE)
    )
    bf <- Rsamtools::BamFile(bam, yieldSize = yield_size)
    open(bf)
    on.exit(close(bf), add = TRUE)
    chunks <- list()
    repeat {
        rec <- Rsamtools::scanBam(bf, param = param)[[1]]
        if (length(rec$qname) == 0) break
        cb <- rec$tag$CB
        ub <- rec$tag$UB
        if (is.null(cb) || is.null(ub)) next
        keep <- !is.na(cb) & !is.na(ub)
        chunks[[length(chunks) + 1]] <- data.table(
            read_id = rec$qname[keep],
            cell_barcode = as.character(cb[keep]),
            umi_seq = as.character(ub[keep]),
            contig_id = as.character(rec$rname[keep])
        )
    }
    dt <- rbindlist(chunks)
    if (nrow(dt) == 0) {
        warning("No reads with CB and UB tags found in ", bam, call. = FALSE)
        dt <- data.table(read_id = character(), cell_barcode = character(),
                         umi_seq = character(), contig_id = character())
    }
    # one record per read name: prefer the record that aligned to a contig
    setorder(dt, read_id, contig_id, na.last = TRUE)
    dt <- dt[!duplicated(read_id)]
    dt[, sample := sample_name]
    dt[]
}
