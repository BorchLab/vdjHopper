library(testthat)
library(data.table)

# --- Test Data ---
# Create a temporary directory for test files
test_dir <- tempfile("test_pair_chains")
dir.create(test_dir)

# Create a sample AIRR tsv file for testing
sample_airr_data <- data.table(
  cell_barcode = c(
    "cell1", "cell1",
    "cell2",
    "cell3",
    "cell4", "cell4", "cell4",
    "cell5", "cell5"
  ),
  locus = c(
    "TRA", "TRB",
    "TRA",
    "TRB",
    "TRA", "TRB", "TRB",
    "TRA", "TRA"
  ),
  v_call = c(
    "TRAV1", "TRBV1",
    "TRAV2",
    "TRBV2",
    "TRAV3", "TRBV3", "TRBV4",
    "TRAV4", "TRAV5"
  ),
  cdr3_aa = c(
    "AAA", "BBB",
    "CCC",
    "DDD",
    "EEE", "FFF", "GGG",
    "HHH", "III"
  )
)

# Create chain_id column
sample_airr_data[, chain_id := paste(v_call, cdr3_aa, sep = "_")]

# Write the sample data to a file
test_airr_file <- file.path(test_dir, "sample_airr.tsv")
fwrite(sample_airr_data, test_airr_file, sep = "\t")


# --- Tests ---
test_that("`pair_chains` correctly pairs and imputes chains", {

  # Run the function
  paired_data <- pair_chains(test_airr_file, chain_type = "TCR", max_iter = 10)

  # 1. Check output type and columns
  expect_s3_class(paired_data, "data.table")
  expect_named(paired_data, c("cell_barcode", "alpha_chain", "beta_chain", "imputed"))

  # 2. Check filtering of bad cells
  # cell4 has two TRBs, cell5 has two TRAs. Both should be excluded.
  expect_false("cell4" %in% paired_data$cell_barcode)
  expect_false("cell5" %in% paired_data$cell_barcode)

  # 3. Check correct identification of observed pairs
  cell1_pair <- paired_data[cell_barcode == "cell1"]
  expect_equal(nrow(cell1_pair), 1)
  expect_equal(cell1_pair$alpha_chain, "TRAV1_AAA")
  expect_equal(cell1_pair$beta_chain, "TRBV1_BBB")
  expect_false(cell1_pair$imputed)

  # 4. Check imputation
  # In this small dataset, cell2 (alpha only) should be paired with the beta from cell3
  # and cell3 (beta only) should be paired with the alpha from cell2.
  # This is a weak test for imputation, but checks the mechanism.
  cell2_pair <- paired_data[cell_barcode == "cell2"]
  expect_equal(nrow(cell2_pair), 1)
  expect_equal(cell2_pair$alpha_chain, "TRAV2_CCC")
  expect_true(cell2_pair$imputed)

  cell3_pair <- paired_data[cell_barcode == "cell3"]
  expect_equal(nrow(cell3_pair), 1)
  expect_equal(cell3_pair$beta_chain, "TRBV2_DDD")
  expect_true(cell3_pair$imputed)
})

# --- Cleanup ---
unlink(test_dir, recursive = TRUE)
