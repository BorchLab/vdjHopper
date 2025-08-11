context("Getting Read IDs to Remove")

test_that("get_reads_to_remove correctly identifies read IDs", {
  # Mock data from resolve_contaminants
  mock_resolved <- data.table::data.table(
    sample = c("SampleA", "SampleB", "SampleA"),
    cell_umi = c("cellumi_1", "cellumi_1", "cellumi_2")
  )

  # Mock data from extract_cell_umis
  mock_cell_data <- data.table::data.table(
    read_id = paste0("read", 1:8),
    cell_barcode = "BC",
    umi_seq = c("umi1", "umi1", "umi1", "umi2", "umi2", "umi3", "umi3", "umi3"),
    sample = c("SampleA", "SampleA", "SampleB", "SampleA", "SampleB", "SampleC", "SampleA", "SampleB")
  )
  mock_cell_data[, cell_umi := paste0("cell", umi_seq)] # a bit simplified

  # Expected reads to remove:
  # - cellumi_1 from SampleA -> read1, read2
  # - cellumi_1 from SampleB -> read3
  # - cellumi_2 from SampleA -> read4
  # Total reads to remove: read1, read2, read3, read4

  result <- get_reads_to_remove(mock_resolved, mock_cell_data)

  # --- Checks ---
  expect_equal(nrow(result), 4)
  expect_equal(sort(result$read_id), c("read1", "read2", "read3", "read4"))

  # Check sample-specific removals
  expect_equal(sort(result[sample == "SampleA", read_id]), c("read1", "read2", "read4"))
  expect_equal(result[sample == "SampleB", read_id], "read3")
})
