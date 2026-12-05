#' Convert AIRR rearrangements to 10x contig annotations
#'
#' @description
#' Converts AIRR-format annotations (for example from [runIgBlast()] run on
#' Cell Ranger contigs) into the columns of
#' `filtered_contig_annotations.csv`, which [scRepertoire::combineTCR()]
#' and [scRepertoire::combineBCR()] read. Following 10x conventions, `cdr3`
#' is the junction amino acid sequence, including the conserved Cys and
#' Phe/Trp, so clonotypes match Cell Ranger output.
#'
#' @param airr A data.frame of AIRR rearrangements, or a path to an AIRR TSV.
#' @param contigs Optional 10x contig annotations (data.frame or path) for
#'   the same contigs. When supplied, `reads`, `umis`, `is_cell` and
#'   `high_confidence` are taken from it, matched by `contig_id`.
#' @param output_file Optional path to write the result as CSV.
#'
#' @return A data.frame in 10x contig annotation format. Cells are grouped
#'   into `raw_clonotype_id`s by their set of productive chains.
#' @seealso [runIgBlast()], [readIgBlast()]
#' @export
#' @examples
#' airr <- data.frame(
#'     sequence_id = c("AAAC-1_contig_1", "AAAC-1_contig_2"),
#'     locus = c("TRB", "TRA"),
#'     v_call = c("TRBV20-1*01", "TRAV29/DV5*01"),
#'     d_call = c("TRBD1*01", NA),
#'     j_call = c("TRBJ1-4*01", "TRAJ49*01"),
#'     c_call = NA,
#'     productive = c("T", "T"),
#'     complete_vdj = c("T", "T"),
#'     junction = c("TGCAGTGCCTCTTTT", "TGTGCAGCATTT"),
#'     junction_aa = c("CSASF", "CAAF"),
#'     sequence = c("ACGT", "ACGT")
#' )
#' exportTo10x(airr)
exportTo10x <- function(airr, contigs = NULL, output_file = NULL) {
    a <- .readContigTable(airr)
    .checkCols(a, c("sequence_id", "locus"), "airr")
    col <- function(name, default = NA) {
        if (name %in% colnames(a)) a[[name]] else rep(default, nrow(a))
    }
    gene <- function(name) {
        g <- .stripAllele(col(name))
        g[is.na(g) | !nzchar(g)] <- "None"
        g
    }
    first_non_null <- function(...) {
        for (n in c(...)) if (n %in% colnames(a)) return(a[[n]])
        rep(NA, nrow(a))
    }
    barcode <- if ("cell_id" %in% colnames(a)) {
        as.character(a$cell_id)
    } else {
        .barcodeFromContig(a$sequence_id)
    }
    productive <- .asLogical(col("productive", FALSE))
    full_length <- .asLogical(col("complete_vdj", FALSE))
    seqs <- col("sequence", NA_character_)
    out <- data.frame(
        barcode = barcode,
        is_cell = TRUE,
        contig_id = as.character(a$sequence_id),
        high_confidence = productive & full_length,
        length = ifelse(is.na(seqs), NA_integer_, nchar(seqs)),
        chain = as.character(a$locus),
        v_gene = gene("v_call"),
        d_gene = gene("d_call"),
        j_gene = gene("j_call"),
        c_gene = gene("c_call"),
        full_length = full_length,
        productive = productive,
        cdr3 = .noneIfMissing(first_non_null("junction_aa", "cdr3_aa")),
        cdr3_nt = .noneIfMissing(first_non_null("junction", "cdr3")),
        reads = first_non_null("consensus_count", "duplicate_count"),
        umis = first_non_null("umi_count"),
        stringsAsFactors = FALSE
    )
    if (!is.null(contigs)) {
        ctg <- .readContigTable(contigs)
        .checkCols(ctg, "contig_id", "contigs")
        m <- match(out$contig_id, ctg$contig_id)
        for (f in intersect(c("reads", "umis", "is_cell", "high_confidence"),
                            colnames(ctg))) {
            vals <- ctg[[f]][m]
            out[[f]] <- if (f %in% c("is_cell", "high_confidence")) {
                ifelse(is.na(m), out[[f]], .asLogical(vals))
            } else {
                ifelse(is.na(m), out[[f]], vals)
            }
        }
    }
    out$raw_clonotype_id <- .clonotypeIds(out)
    out$raw_consensus_id <- NA_character_
    if (!is.null(output_file)) {
        utils::write.csv(out, output_file, row.names = FALSE, na = "")
    }
    out
}

.noneIfMissing <- function(x) {
    x <- as.character(x)
    x[is.na(x) | !nzchar(x)] <- "None"
    x
}

.clonotypeIds <- function(df) {
    ok <- df$productive & df$cdr3 != "None"
    key <- tapply(paste(df$chain, df$cdr3)[ok], df$barcode[ok], function(k) {
        paste(sort(unique(k)), collapse = "|")
    })
    ids <- paste0("clonotype", as.integer(factor(key)))
    names(ids) <- names(key)
    unname(ids[df$barcode])
}
