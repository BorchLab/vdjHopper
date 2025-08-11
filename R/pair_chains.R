#' Perform TCR/BCR chain pairing using an Expectation-Maximization algorithm
#'
#' This function takes VDJ sequencing data that has been annotated by IgBLAST
#' (in AIRR format) and uses an EM algorithm to determine the most likely
#' alpha/beta (TCR) or heavy/light (BCR) chain pairings for each cell.
#'
#' @param igblast_file A string specifying the path to the IgBLAST output file.
#'   The file must be in AIRR (Adaptive Immune Receptor Repertoire) format,
#'   which is a tab-separated file with a ".tsv" extension.
#' @param chain_type A string, either "TCR" or "BCR", indicating the receptor
#'   type. This determines which V-gene loci are treated as alpha/heavy vs.
#'   beta/light chains.
#' @param max_iter An integer specifying the maximum number of iterations for the
#'   EM algorithm. Default is 100.
#' @param tol A numeric value specifying the convergence tolerance for the EM
#'   algorithm. The algorithm stops when the maximum change in frequency
#'   estimates is below this tolerance. Default is 1e-4.
#'
#' @return A \code{data.table} with the following columns:
#'   \itemize{
#'     \item \code{cell_barcode}: The barcode of the cell.
#'     \item \code{alpha_chain}: The identifier for the alpha (TCR) or heavy (BCR) chain.
#'     \item \code{beta_chain}: The identifier for the beta (TCR) or light (BCR) chain.
#'     \item \code{imputed}: A logical value indicating whether the pair was imputed.
#'   }
#'
#' @importFrom data.table as.data.table fread dcast copy
#' @importFrom stats runif
#' @export
pair_chains <- function(igblast_file, chain_type = "TCR", max_iter = 100, tol = 1e-4) {

  # --- 1. Input Validation and Data Loading ---
  if (!file.exists(igblast_file)) {
    stop("IgBLAST file not found: ", igblast_file)
  }
  if (!chain_type %in% c("TCR", "BCR")) {
    stop("chain_type must be either 'TCR' or 'BCR'.")
  }

  message("Reading IgBLAST data from: ", igblast_file)
  dt <- data.table::fread(igblast_file, na.strings = "")

  # --- 2. Pre-processing and Filtering ---
  message("Preprocessing and filtering the data...")

  if (chain_type == "TCR") {
    alpha_loci <- "TRA"
    beta_loci <- "TRB"
  } else { # BCR
    alpha_loci <- "IGH"
    beta_loci <- c("IGK", "IGL")
  }

  # Use a robust chain identifier
  dt[, chain_id := paste(v_call, cdr3_aa, sep = "_")]
  dt <- dt[!is.na(chain_id) & chain_id != "NA_NA"]

  # Separate alpha and beta chains
  alpha_chains <- dt[locus %in% alpha_loci, .(cell_barcode, chain_id)]
  beta_chains <- dt[locus %in% beta_loci, .(cell_barcode, chain_id)]

  # Filter out cells with more than one unique chain of each type
  alpha_counts <- alpha_chains[, .(N = uniqueN(chain_id)), by = cell_barcode]
  beta_counts <- beta_chains[, .(N = uniqueN(chain_id)), by = cell_barcode]

  bad_barcodes <- unique(c(
    alpha_counts[N > 1, cell_barcode],
    beta_counts[N > 1, cell_barcode]
  ))

  if (length(bad_barcodes) > 0) {
    message("  ...found and removed ", length(bad_barcodes), " cells with more than one alpha or beta chain.")
    alpha_chains <- alpha_chains[!cell_barcode %in% bad_barcodes]
    beta_chains <- beta_chains[!cell_barcode %in% bad_barcodes]
  }

  # --- 3. Prepare data for EM ---
  # Combine observed pairs
  observed_pairs <- merge(alpha_chains, beta_chains, by = "cell_barcode")
  setnames(observed_pairs, c("chain_id.x", "chain_id.y"), c("alpha", "beta"))

  # Get cells with only one chain
  single_alpha <- alpha_chains[!cell_barcode %in% observed_pairs$cell_barcode]
  setnames(single_alpha, "chain_id", "alpha")
  single_beta <- beta_chains[!cell_barcode %in% observed_pairs$cell_barcode]
  setnames(single_beta, "chain_id", "beta")

  unique_alphas <- unique(c(observed_pairs$alpha, single_alpha$alpha))
  unique_betas <- unique(c(observed_pairs$beta, single_beta$beta))

  # --- 4. EM Algorithm ---
  message("Running EM algorithm...")

  # Initialization
  # Use observed frequencies for pairs we see, and add a small noise for others
  pair_freq <- dcast(observed_pairs[, .N, by = .(alpha, beta)], alpha ~ beta, value.var = "N", fill = 0)
  pair_freq_matrix <- as.matrix(pair_freq, rownames = "alpha")

  # Add rows/cols for chains that only appear singly
  missing_alphas <- setdiff(unique_alphas, rownames(pair_freq_matrix))
  missing_betas <- setdiff(unique_betas, colnames(pair_freq_matrix))

  pair_freq_matrix <- rbind(pair_freq_matrix, matrix(0, nrow = length(missing_alphas), ncol = ncol(pair_freq_matrix), dimnames = list(missing_alphas)))
  pair_freq_matrix <- cbind(pair_freq_matrix, matrix(0, nrow = nrow(pair_freq_matrix), ncol = length(missing_betas), dimnames = list(NULL, missing_betas)))

  # Add a small amount of noise to avoid zero probabilities
  pair_freq_matrix <- pair_freq_matrix + runif(length(pair_freq_matrix), 0, 1e-9)
  pair_freq_matrix <- pair_freq_matrix / sum(pair_freq_matrix)

  # EM iterations
  for (i in 1:max_iter) {
    old_pair_freq_matrix <- pair_freq_matrix

    # E-step: Calculate expected counts
    # For observed pairs, the expectation is just the count
    expected_counts <- dcast(observed_pairs[,.N,by=.(alpha,beta)], alpha ~ beta, value.var="N", fill=0)
    expected_counts_matrix <- as.matrix(expected_counts, rownames="alpha")

    # For single alphas, distribute their count among betas based on current pair frequencies
    if (nrow(single_alpha) > 0) {
      alpha_expectations <- pair_freq_matrix[single_alpha$alpha, , drop = FALSE]
      alpha_expectations <- sweep(alpha_expectations, 1, rowSums(alpha_expectations), "/")
      for(j in 1:nrow(single_alpha)) {
         a <- single_alpha$alpha[j]
         expected_counts_matrix[a, ] <- expected_counts_matrix[a, ] + alpha_expectations[a, ]
      }
    }

    # For single betas, distribute their count among alphas
    if (nrow(single_beta) > 0) {
      beta_expectations <- pair_freq_matrix[, single_beta$beta, drop = FALSE]
      beta_expectations <- sweep(beta_expectations, 2, colSums(beta_expectations), "/")
      for(j in 1:nrow(single_beta)) {
        b <- single_beta$beta[j]
        expected_counts_matrix[, b] <- expected_counts_matrix[, b] + beta_expectations[, b]
      }
    }

    # M-step: Update frequencies
    pair_freq_matrix <- expected_counts_matrix / sum(expected_counts_matrix)

    # Check for convergence
    diff <- max(abs(pair_freq_matrix - old_pair_freq_matrix))
    if (diff < tol) {
      message("  ...converged after ", i, " iterations.")
      break
    }
    if (i == max_iter) {
      warning("EM algorithm did not converge after ", max_iter, " iterations.")
    }
  }

  # --- 5. Generate Final Paired List ---
  message("Generating final paired list...")

  # Start with the observed pairs
  final_pairs <- observed_pairs[, .(cell_barcode, alpha_chain = alpha, beta_chain = beta, imputed = FALSE)]

  # Impute pairs for single-chain cells
  if (nrow(single_alpha) > 0) {
    imputed_betas <- apply(pair_freq_matrix[single_alpha$alpha, , drop = FALSE], 1, function(row) {
      if (all(is.na(row)) || all(row==0)) return(NA_character_)
      colnames(pair_freq_matrix)[which.max(row)]
    })
    imputed_for_alpha <- data.table(cell_barcode = single_alpha$cell_barcode, alpha_chain = single_alpha$alpha, beta_chain = imputed_betas, imputed = TRUE)
    final_pairs <- rbind(final_pairs, imputed_for_alpha)
  }

  if (nrow(single_beta) > 0) {
     imputed_alphas <- apply(pair_freq_matrix[, single_beta$beta, drop = FALSE], 2, function(col) {
      if (all(is.na(col)) || all(col==0)) return(NA_character_)
      rownames(pair_freq_matrix)[which.max(col)]
    })
    imputed_for_beta <- data.table(cell_barcode = single_beta$cell_barcode, alpha_chain = imputed_alphas, beta_chain = single_beta$beta, imputed = TRUE)
    final_pairs <- rbind(final_pairs, imputed_for_beta)
  }

  final_pairs <- final_pairs[!is.na(alpha_chain) & !is.na(beta_chain)]
  message("Chain pairing complete. Found ", nrow(final_pairs), " pairs.")
  return(final_pairs)
}
