#' Plot the sample-to-sample barcode-hopping matrix
#'
#' @param x A `vdjHopperResult` from [runDecontamination()].
#' @param value Count `"cell_umis"` (default) or `"reads"`.
#'
#' @return A `ggplot` object: a heatmap with source samples on the y axis
#'   and recipient samples on the x axis.
#' @seealso [hoppingMatrix()]
#' @export
#' @examples
#' ex <- loadExampleData()
#' res <- runDecontamination(ex$vdj_dir, verbose = FALSE)
#' plotHoppingMatrix(res)
plotHoppingMatrix <- function(x, value = c("cell_umis", "reads")) {
    value <- match.arg(value)
    m <- hoppingMatrix(x, value = value)
    df <- as.data.frame(as.table(m), stringsAsFactors = FALSE)
    colnames(df) <- c("source", "recipient", "n")
    lab <- if (value == "cell_umis") "Hopped cellUMIs" else "Hopped reads"
    ggplot2::ggplot(df, ggplot2::aes(x = .data$recipient, y = .data$source,
                                     fill = .data$n)) +
        ggplot2::geom_tile(color = "white") +
        ggplot2::geom_text(ggplot2::aes(label = .data$n)) +
        ggplot2::scale_fill_gradient(low = "#f7f7f7", high = "#b2182b",
                                     name = lab) +
        ggplot2::labs(x = "Recipient sample (removed from)",
                      y = "Source sample (kept in)") +
        ggplot2::coord_equal() +
        ggplot2::theme_minimal()
}

#' Plot the dominant-sample read fraction of shared cellUMIs
#'
#' @description
#' For each cellUMI found in more than one sample, plots the share of its
#' reads held by the sample with the most reads. Hopped molecules usually
#' sit close to 1. Values near `1 / n_samples` mean the source cannot be
#' told apart. The dashed line marks `threshold`. Use this plot to choose
#' `contamination_threshold`.
#'
#' @param x A `vdjHopperResult` from [runDecontamination()].
#' @param threshold Position of the threshold line. Defaults to the
#'   threshold used in `x`.
#' @param binwidth Histogram bin width.
#'
#' @return A `ggplot` object.
#' @export
#' @examples
#' ex <- loadExampleData()
#' res <- runDecontamination(ex$vdj_dir, verbose = FALSE)
#' plotSwapFraction(res)
plotSwapFraction <- function(x,
                             threshold = x$parameters$contamination_threshold,
                             binwidth = 0.025) {
    .checkResult(x)
    ct <- x$contaminants
    df <- if (nrow(ct) > 0) {
        as.data.frame(ct[, .(dominant_frac = max(frac)), by = cell_umi])
    } else {
        data.frame(cell_umi = character(), dominant_frac = numeric())
    }
    df$outcome <- ifelse(df$dominant_frac >= threshold,
                         "kept in dominant sample", "removed from all")
    ggplot2::ggplot(df, ggplot2::aes(x = .data$dominant_frac,
                                     fill = .data$outcome)) +
        ggplot2::geom_histogram(binwidth = binwidth, boundary = 1,
                                color = "white") +
        ggplot2::geom_vline(xintercept = threshold, linetype = "dashed") +
        ggplot2::scale_fill_manual(values = c(
            "kept in dominant sample" = "#2166ac",
            "removed from all" = "#b2182b")) +
        ggplot2::scale_x_continuous(limits = c(0, 1.0001)) +
        ggplot2::labs(x = "Fraction of reads in dominant sample",
                      y = "Shared cellUMIs", fill = NULL) +
        ggplot2::theme_minimal() +
        ggplot2::theme(legend.position = "bottom")
}

#' Plot per-sample decontamination results
#'
#' @param x A `vdjHopperResult` from [runDecontamination()].
#'
#' @return A `ggplot` object with one panel per metric: percent of reads
#'   removed, contigs removed and cells lost (the last two only when contig
#'   tables were cleaned).
#' @seealso [summarizeContamination()]
#' @export
#' @examples
#' ex <- loadExampleData()
#' res <- runDecontamination(ex$vdj_dir, verbose = FALSE)
#' plotContaminationSummary(res)
plotContaminationSummary <- function(x) {
    s <- summarizeContamination(x)
    metrics <- c("% reads removed" = "pct_reads_removed",
                 "Contigs removed" = "n_contigs_removed",
                 "Cells lost" = "n_cells_lost")
    df <- do.call(rbind, lapply(names(metrics), function(m) {
        data.frame(sample = s$sample, metric = m, value = s[[metrics[[m]]]])
    }))
    df <- df[!is.na(df$value), ]
    df$metric <- factor(df$metric, levels = names(metrics))
    ggplot2::ggplot(df, ggplot2::aes(x = .data$sample, y = .data$value)) +
        ggplot2::geom_col(fill = "#4d4d4d") +
        ggplot2::facet_wrap(~metric, scales = "free_y") +
        ggplot2::labs(x = NULL, y = NULL) +
        ggplot2::theme_minimal()
}
