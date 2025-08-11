context("Identifying Contaminants")

test_that("identify_contaminants correctly finds shared cellUMIs", {
  # Create mock data similar to the vignette
  mock_data <- data.table::data.table(
    read_id = paste0("read", 1:15),
    cell_barcode = c(rep("AAACCTGAGT", 10), rep("AAACCTGCCA", 5)),
    umi_seq = c(
      rep("CCT", 5),      # Real UMI in SampleA
      rep("GGT", 3),      # Contaminant UMI from SampleB
      rep("TTA", 2),      # Unique UMI in SampleA
      rep("GGT", 4),      # Real UMI in SampleB
      "AAA"               # Unique UMI in SampleB
    ),
    sample = c(rep("SampleA", 10), rep("SampleB", 5))
  )

  result <- identify_contaminants(mock_data)

  # --- Checks ---
  # 1. The output should be a data.table
  expect_true(data.table::is.data.table(result))

  # 2. There should be only one contaminated cellUMI in this mock data
  expect_equal(nrow(result), 1)

  # 3. Check the values of the identified contaminant
  contaminant_row <- result[1, ]
  expect_equal(contaminant_row$cell_umi, "AAACCTGCCA_GGT")
  expect_equal(contaminant_row$n_samples, 2)

  # The order of sample counts can vary, so we check for both possibilities
  expect_true(
    contaminant_row$sample_counts == "SampleA=3:SampleB=4" ||
    contaminant_row$sample_counts == "SampleB=4:SampleA=3"
  )
})

test_that("identify_contaminants returns empty table when no contamination", {
  # Create mock data with no shared cellUMIs
  mock_data_clean <- data.table::data.table(
    read_id = paste0("read", 1:5),
    cell_barcode = c("AAAC", "AAAC", "BBBC", "BBBC", "CCCC"),
    umi_seq = c("ATT", "ATT", "GGC", "GGC", "TTA"),
    sample = c("SampleA", "SampleA", "SampleB", "SampleB", "SampleC")
  )

  result <- identify_contaminants(mock_data_clean)

  # --- Checks ---
  expect_true(data.table::is.data.table(result))
  expect_equal(nrow(result), 0)
})
