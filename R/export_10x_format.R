#' Export VDJ data to a 10x-Genomics-like CSV format
#'
#' This function takes an AIRR-formatted file and a paired-chain file and
#' consolidates them into a single CSV file resembling the 10x Genomics
#' format for VDJ sequences.
#'
#' @param airr_file Path to the AIRR-formatted TSV file from IgBLAST.
#' @param paired_chains_file Path to the TSV file with paired chain information,
#'   as produced by \code{pair_chains}.
#' @param output_file Path for the output CSV file.
#'
#' @importFrom data.table fread fwrite as.data.table setnames setcolorder
#' @export
export_to_10x_format <- function(airr_file, paired_chains_file, output_file) {
  # 1. Read input files
  airr_data <- data.table::fread(airr_file, na.strings = "")
  paired_chains <- data.table::fread(paired_chains_file, na.strings = "")

  # In case the AIRR file has `cell_barcode` instead of `cell_id`
  if ("cell_barcode" %in% names(airr_data) && !"cell_id" %in% names(airr_data)) {
    data.table::setnames(airr_data, "cell_barcode", "cell_id")
  }
  if ("cell_barcode" %in% names(paired_chains) && !"cell_id" %in% names(paired_chains)) {
    data.table::setnames(paired_chains, "cell_barcode", "cell_id")
  }

  # 2. Generate clonotype IDs from paired chains
  paired_chains[, clonotype_pair := paste(alpha_chain, beta_chain, sep = "_")]
  clonotype_ids <- data.table::as.data.table(
    unique(paired_chains$clonotype_pair)
  )[, `:=`(raw_clonotype_id = paste0("clonotype", .I))]
  data.table::setnames(clonotype_ids, "V1", "clonotype_pair")

  paired_chains <- merge(paired_chains, clonotype_ids, by = "clonotype_pair")

  # 3. Merge clonotype info into AIRR data
  merged_data <- merge(airr_data, paired_chains[, c("cell_id", "raw_clonotype_id")], by = "cell_id", all.x = TRUE)

  # 4. Create the 10x formatted data frame
  get_col <- function(data, col_name) {
    if (col_name %in% names(data)) data[[col_name]] else NA
  }

  final_dt <- data.table::data.table()
  final_dt[, barcode := get_col(merged_data, "cell_id")]
  final_dt[, is_cell := TRUE]
  final_dt[, contig_id := get_col(merged_data, "sequence_id")]

  productive_vals <- get_col(merged_data, "productive")
  complete_vdj_vals <- get_col(merged_data, "complete_vdj")
  final_dt[, high_confidence := ifelse(is.na(productive_vals) | is.na(complete_vdj_vals), FALSE, productive_vals & complete_vdj_vals)]

  final_dt[, length := nchar(get_col(merged_data, "sequence"))]
  final_dt[, chain := get_col(merged_data, "locus")]
  final_dt[, v_gene := get_col(merged_data, "v_call")]
  final_dt[, d_gene := get_col(merged_data, "d_call")]
  final_dt[, j_gene := get_col(merged_data, "j_call")]
  final_dt[, c_gene := get_col(merged_data, "c_call")]
  final_dt[, full_length := get_col(merged_data, "complete_vdj")]
  final_dt[, productive := get_col(merged_data, "productive")]
  final_dt[, fwr1 := get_col(merged_data, "fwr1_aa")]
  final_dt[, fwr1_nt := get_col(merged_data, "fwr1")]
  final_dt[, cdr1 := get_col(merged_data, "cdr1_aa")]
  final_dt[, cdr1_nt := get_col(merged_data, "cdr1")]
  final_dt[, fwr2 := get_col(merged_data, "fwr2_aa")]
  final_dt[, fwr2_nt := get_col(merged_data, "fwr2")]
  final_dt[, cdr2 := get_col(merged_data, "cdr2_aa")]
  final_dt[, cdr2_nt := get_col(merged_data, "cdr2")]
  final_dt[, fwr3 := get_col(merged_data, "fwr3_aa")]
  final_dt[, fwr3_nt := get_col(merged_data, "fwr3")]
  final_dt[, cdr3 := get_col(merged_data, "cdr3_aa")]
  final_dt[, cdr3_nt := get_col(merged_data, "cdr3")]
  final_dt[, fwr4 := get_col(merged_data, "fwr4_aa")]
  final_dt[, fwr4_nt := get_col(merged_data, "fwr4")]
  final_dt[, reads := get_col(merged_data, "consensus_count")]
  final_dt[, umis := get_col(merged_data, "umi_count")]
  final_dt[, raw_clonotype_id := get_col(merged_data, "raw_clonotype_id")]
  final_dt[, raw_consensus_id := NA_character_]
  final_dt[, exact_subclonotype_id := NA_character_]

  desired_headers <- c(
    "barcode", "is_cell", "contig_id", "high_confidence", "length", "chain",
    "v_gene", "d_gene", "j_gene", "c_gene", "full_length", "productive",
    "fwr1", "fwr1_nt", "cdr1", "cdr1_nt", "fwr2", "fwr2_nt", "cdr2", "cdr2_nt",
    "fwr3", "fwr3_nt", "cdr3", "cdr3_nt", "fwr4", "fwr4_nt", "reads", "umis",
    "raw_clonotype_id", "raw_consensus_id", "exact_subclonotype_id"
  )
  data.table::setcolorder(final_dt, desired_headers)

  # 5. Write to output file
  data.table::fwrite(final_dt, file = output_file, sep = ",")
  message("Successfully exported data to: ", output_file)
}
