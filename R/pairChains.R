#' Pair TCR/BCR chains and impute missing partners with EM
#'
#' @description
#' Cells often come out with only one receptor chain (for example TRB but no
#' TRA), usually because the partner transcript dropped out. `pairChains()`
#' estimates chain-pair frequencies from fully paired cells with an
#' Expectation-Maximization (EM) algorithm, using the single-chain cells as
#' observations with a missing partner. It then assigns a partner to a
#' single-chain cell only when the evidence is strong enough.
#'
#' A chain is identified by its V gene (allele removed) and its CDR3 amino
#' acid junction. The candidate partners of a single chain are limited to
#' the partners it has been seen with in paired cells. A chain that was never
#' seen paired is therefore never imputed, and the result is deterministic.
#'
#' @param input Contig data in 10x or AIRR format. One of:
#'   * a data.frame;
#'   * a named list of data.frames, such as the output of [cleanContigs()]
#'     or [scRepertoire::loadContigs()] (names are sample names);
#'   * a path to a CSV/TSV file.
#'
#'   Barcodes are taken from `barcode` or `cell_id`, or parsed from
#'   `contig_id`/`sequence_id` (`<barcode>_contig_<n>`). Non-productive
#'   contigs are ignored when a `productive` column is present.
#' @param chain_type `"TCR"` (pairs TRA with TRB) or `"BCR"` (pairs IGH with
#'   IGK/IGL).
#' @param min_posterior Minimum posterior probability of the best partner
#'   needed to impute it. Defaults to 0.5.
#' @param min_support Minimum number of fully paired cells that carry the
#'   imputed pair. Defaults to 2.
#' @param max_iter Maximum number of EM iterations.
#' @param tol Convergence tolerance on the pair frequencies.
#' @param output `"pairs"` returns one row per cell. `"contigs"` returns the
#'   input contigs with imputed partner chains appended (`imputed = TRUE`),
#'   ready for [scRepertoire::combineTCR()].
#'
#' @return
#' For `output = "pairs"`, a [data.table::data.table] with one row per cell
#' and columns `sample`, `barcode`, `chain1` (TRA/IGH), `chain2` (TRB/light
#' chain), `status`, `imputed`, `posterior` and `support`. `status` is one of
#' `"paired"`, `"imputed"`, `"single"` (no confident partner) or `"multi"`
#' (more than one chain of a type; left untouched).
#'
#' For `output = "contigs"`, a named list of data.frames with the input
#' columns plus a logical `imputed` column. Each imputed row copies the V,
#' D, J, C and CDR3 fields of a representative contig of the partner chain.
#' Its `reads` and `umis` are set to 0 and its contig id ends in
#' `_imputed`.
#'
#' @export
#' @examples
#' ex <- loadExampleData()
#' contigs <- lapply(ex$contigs, read.csv)
#' pairs <- pairChains(contigs, chain_type = "TCR")
#' table(pairs$status)
#' pairs[pairs$imputed, ]
pairChains <- function(input, chain_type = c("TCR", "BCR"),
                       min_posterior = 0.5, min_support = 2,
                       max_iter = 100, tol = 1e-6,
                       output = c("pairs", "contigs")) {
    chain_type <- match.arg(chain_type)
    output <- match.arg(output)
    tables <- .pairInput(input)
    long <- rbindlist(lapply(names(tables), function(s) {
        .chainTable(tables[[s]], s)
    }))
    loci <- if (chain_type == "TCR") {
        list(c("TRA"), c("TRB"))
    } else {
        list(c("IGH"), c("IGK", "IGL"))
    }
    long <- long[locus %in% unlist(loci)]
    long[, group := ifelse(locus %in% loci[[1]], 1L, 2L)]

    cells <- long[, .(n_a = uniqueN(chain_key[group == 1L]),
                      n_b = uniqueN(chain_key[group == 2L]),
                      a = paste(unique(chain_key[group == 1L]),
                                collapse = ";"),
                      b = paste(unique(chain_key[group == 2L]),
                                collapse = ";")),
                  by = .(sample, barcode)]
    cells[, status := ifelse(n_a > 1 | n_b > 1, "multi",
                             ifelse(n_a == 1 & n_b == 1, "paired", "single"))]
    pairs_obs <- cells[status == "paired", .(n_ab = .N), by = .(a, b)]
    theta <- .emPairs(pairs_obs,
                      cells[status == "single" & n_a == 1, .(m_a = .N),
                            by = a],
                      cells[status == "single" & n_b == 1, .(m_b = .N),
                            by = b],
                      max_iter, tol)

    cells[, `:=`(imputed = FALSE, posterior = NA_real_,
                 support = NA_integer_)]
    cells[status == "paired", posterior := 1]
    if (nrow(theta) > 0) {
        best_b <- theta[, .(b = b[which.max(theta)],
                            posterior = max(theta) / sum(theta),
                            support = n_ab[which.max(theta)]), by = a]
        best_a <- theta[, .(a = a[which.max(theta)],
                            posterior = max(theta) / sum(theta),
                            support = n_ab[which.max(theta)]), by = b]
        ia <- cells$status == "single" & cells$n_a == 1
        m <- match(cells$a[ia], best_b$a)
        cells$b[ia] <- ifelse(is.na(m), "", best_b$b[m])
        cells$posterior[ia] <- best_b$posterior[m]
        cells$support[ia] <- best_b$support[m]
        ib <- cells$status == "single" & cells$n_b == 1
        m <- match(cells$b[ib], best_a$b)
        cells$a[ib] <- ifelse(is.na(m), "", best_a$a[m])
        cells$posterior[ib] <- best_a$posterior[m]
        cells$support[ib] <- best_a$support[m]
        ok <- cells$status == "single" & !is.na(cells$posterior) &
            cells$posterior >= min_posterior &
            cells$support >= min_support
        cells$status[ok] <- "imputed"
        cells$imputed[ok] <- TRUE
        drop <- cells$status == "single"
        cells$a[drop & cells$n_a == 0] <- ""
        cells$b[drop & cells$n_b == 0] <- ""
    }
    cells[a == "", a := NA_character_]
    cells[b == "", b := NA_character_]
    pairs <- cells[, .(sample, barcode, chain1 = a, chain2 = b, status,
                       imputed, posterior, support)]
    setorder(pairs, sample, barcode)
    if (output == "pairs") return(pairs[])
    .imputeContigs(tables, long, pairs)
}

# Normalize pairChains() input to a named list of data.frames
.pairInput <- function(input) {
    if (is.character(input) && length(input) == 1) {
        input <- list(sample = .readContigTable(input))
    } else if (is.data.frame(input)) {
        if ("sample" %in% colnames(input)) {
            input <- split(as.data.frame(input), input$sample)
        } else {
            input <- list(sample = as.data.frame(input))
        }
    }
    if (!is.list(input) || length(input) == 0) {
        stop("`input` must be a data.frame, a named list of data.frames or ",
             "a file path.", call. = FALSE)
    }
    if (is.null(names(input))) {
        names(input) <- paste0("sample", seq_along(input))
    }
    lapply(input, .readContigTable)
}

# One row per productive contig: sample, barcode, locus, chain_key, row_id
.chainTable <- function(df, sample_name) {
    cn <- colnames(df)
    pick <- function(opts) {
        hit <- intersect(opts, cn)
        if (length(hit) == 0) NA_character_ else hit[1]
    }
    bc_col <- pick(c("barcode", "cell_id"))
    id_col <- pick(c("contig_id", "sequence_id"))
    locus_col <- pick(c("chain", "locus"))
    v_col <- pick(c("v_gene", "v_call"))
    cdr3_col <- pick(c("junction_aa", "cdr3", "cdr3_aa"))
    if (is.na(locus_col) || is.na(v_col) || is.na(cdr3_col)) {
        stop("Contigs for sample '", sample_name, "' need chain/locus, ",
             "v_gene/v_call and cdr3/junction_aa columns.", call. = FALSE)
    }
    if (is.na(bc_col) && is.na(id_col)) {
        stop("Contigs for sample '", sample_name, "' need a barcode, ",
             "cell_id, contig_id or sequence_id column.", call. = FALSE)
    }
    bc <- if (!is.na(bc_col)) {
        as.character(df[[bc_col]])
    } else {
        .barcodeFromContig(df[[id_col]])
    }
    dt <- data.table(sample = sample_name, barcode = bc,
                     locus = as.character(df[[locus_col]]),
                     v = .stripAllele(df[[v_col]]),
                     cdr3 = as.character(df[[cdr3_col]]),
                     row_id = seq_len(nrow(df)))
    if ("productive" %in% cn) {
        dt <- dt[.asLogical(df$productive)]
    }
    dt <- dt[!is.na(v) & !is.na(cdr3) & nzchar(cdr3) & cdr3 != "None"]
    dt[, chain_key := paste(v, cdr3, sep = "_")]
    dt[, .(sample, barcode, locus, chain_key, row_id)]
}

# EM over the support of observed pairs.
# theta_ab: joint frequency of pair (a, b); singles with key a spread their
# mass over partners b observed with a, proportional to theta_ab.
.emPairs <- function(pairs_obs, single_a, single_b, max_iter, tol) {
    if (nrow(pairs_obs) == 0) {
        return(data.table(a = character(), b = character(),
                          n_ab = integer(), theta = numeric()))
    }
    th <- copy(pairs_obs)
    th[, m_a := single_a$m_a[match(a, single_a$a)]]
    th[, m_b := single_b$m_b[match(b, single_b$b)]]
    th[is.na(m_a), m_a := 0L]
    th[is.na(m_b), m_b := 0L]
    sa <- unique(th[, .(a, m_a)])
    sb <- unique(th[, .(b, m_b)])
    total <- sum(th$n_ab) + sum(sa$m_a) + sum(sb$m_b)
    th[, theta := n_ab / sum(n_ab)]
    for (i in seq_len(max_iter)) {
        old <- th$theta
        th[, sum_a := sum(theta), by = a]
        th[, sum_b := sum(theta), by = b]
        th[, exp_ab := m_a * theta / sum_a + m_b * theta / sum_b]
        th[, theta := (n_ab + exp_ab) / total]
        if (max(abs(th$theta - old)) < tol) break
    }
    th[, .(a, b, n_ab, theta)]
}

# Append imputed partner contigs to the input tables
.imputeContigs <- function(tables, long, pairs) {
    imp <- pairs[imputed == TRUE]
    lapply(stats::setNames(names(tables), names(tables)), function(s) {
        df <- tables[[s]]
        df$imputed <- FALSE
        add <- imp[sample == s]
        if (nrow(add) == 0) return(df)
        obs <- long[sample == s]
        new_rows <- lapply(seq_len(nrow(add)), function(i) {
            have <- obs[barcode == add$barcode[i], chain_key]
            need <- setdiff(c(add$chain1[i], add$chain2[i]), have)
            donor <- long[chain_key == need[1]]
            if (nrow(donor) == 0) return(NULL)
            src <- tables[[donor$sample[1]]][donor$row_id[1], , drop = FALSE]
            src$imputed <- TRUE
            src <- .relabelContig(src, add$barcode[i])
            src
        })
        new_rows <- new_rows[!vapply(new_rows, is.null, logical(1))]
        if (length(new_rows) == 0) return(df)
        out <- rbind(df, do.call(rbind, new_rows))
        rownames(out) <- NULL
        out
    })
}

.relabelContig <- function(row, barcode) {
    for (col in intersect(c("barcode", "cell_id"), colnames(row))) {
        row[[col]] <- barcode
    }
    for (col in intersect(c("contig_id", "sequence_id"), colnames(row))) {
        row[[col]] <- paste0(barcode, "_imputed")
    }
    for (col in intersect(c("reads", "umis", "consensus_count", "umi_count",
                            "duplicate_count"), colnames(row))) {
        row[[col]] <- 0
    }
    row
}
