#' vdjHopper: barcode-hopping decontamination for single-cell V(D)J data
#'
#' @description
#' `vdjHopper` finds reads that have hopped between multiplexed single-cell
#' V(D)J libraries and removes them. A *cellUMI* (a cell barcode plus a UMI)
#' that turns up in more than one sample is either assigned to the sample
#' holding most of its reads or removed from every sample. The removals are
#' then carried through to contigs and cells.
#'
#' The main entry points are:
#' * [runDecontamination()]: the full workflow, from Cell Ranger BAMs to
#'   cleaned 10x contig tables that [scRepertoire::combineTCR()] and
#'   [scRepertoire::combineBCR()] can read.
#' * [extractCellUMIs()], [identifyContaminants()], [resolveContaminants()],
#'   [getReadsToRemove()], [cleanContigs()] and [filterFastqs()]: the
#'   individual steps.
#' * [summarizeContamination()], [hoppingMatrix()], [getCellHopping()],
#'   [plotHoppingMatrix()], [plotSwapFraction()] and
#'   [plotContaminationSummary()]: quality control.
#' * [pairChains()], [runIgBlast()], [readIgBlast()], [exportTo10x()] and
#'   [createIgBlastDb()]: optional downstream helpers.
#'
#' @keywords internal
#' @importFrom data.table := .N .SD .I .GRP data.table as.data.table fread
#'   fwrite rbindlist setnames setorder setkeyv setcolorder uniqueN copy
#'   is.data.table set
#' @importFrom ggplot2 .data
"_PACKAGE"

utils::globalVariables(c(
    ".", "barcode", "cell_barcode", "cell_umi", "chain", "chain_key",
    "contig_id", "frac", "group", "is_max", "key", "n_a", "n_b", "n_ab",
    "n_max", "n_reads", "n_removed", "n_samples", "posterior", "read_id",
    "reads", "recipient", "sample", "source_sample", "support", "theta",
    "total_reads", "umi_seq", "umis", "exp_ab", "sum_a", "sum_b", "m_a",
    "m_b", "partner", "rank", "row_id", "status", "n_umis", "n_umis_removed",
    "n_contigs", "n_contigs_removed", "reads_removed", "umis_removed",
    "vdjhopper_umis_removed", "vdjhopper_reads_removed", "source", "value",
    "n_cell_umis", "kept", "dominant_frac", "sample_counts", "n_left",
    "frac_removed", "all_contigs_removed", "pct_reads_removed",
    "n_reads_removed", "locus", "a", "b", "v", "cdr3", "imputed"
))
