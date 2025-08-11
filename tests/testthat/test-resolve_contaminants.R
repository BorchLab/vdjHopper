context("Resolving Contaminants")

test_that("resolve_contaminants removes from all samples when below threshold", {
  # Mock data where swap fraction is 4/(3+4) = 0.57, which is < 0.8
  mock_contam_data <- data.table::data.table(
    cell_umi = "cellumi_1",
    n_samples = 2,
    sample_counts = "SampleA=3:SampleB=4"
  )

  result <- resolve_contaminants(mock_contam_data, contamination_threshold = 0.8)

  # --- Checks ---
  expect_equal(nrow(result), 2)
  expect_equal(sort(result$sample), c("SampleA", "SampleB"))
  expect_equal(result$cell_umi, c("cellumi_1", "cellumi_1"))
})

test_that("resolve_contaminants removes from one sample when above threshold", {
  # Mock data where swap fraction is 8/(2+8) = 0.8, which is >= 0.8
  mock_contam_data <- data.table::data.table(
    cell_umi = "cellumi_2",
    n_samples = 2,
    sample_counts = "SampleA=2:SampleB=8"
  )

  result <- resolve_contaminants(mock_contam_data, contamination_threshold = 0.8)

  # --- Checks ---
  # Should only remove from SampleA
  expect_equal(nrow(result), 1)
  expect_equal(result$sample, "SampleA")
  expect_equal(result$cell_umi, "cellumi_2")
})

test_that("resolve_contaminants handles multiple contaminants", {
  mock_contam_data <- data.table::data.table(
    cell_umi = c("cellumi_1", "cellumi_2"),
    n_samples = c(2, 2),
    sample_counts = c("SampleA=3:SampleB=4", "SampleA=2:SampleB=8")
  )

  result <- resolve_contaminants(mock_contam_data, contamination_threshold = 0.8)

  # --- Checks ---
  # cellumi_1 removed from both, cellumi_2 removed from SampleA
  expect_equal(nrow(result), 3)

  # Check the rows for cellumi_1
  res_1 <- result[cell_umi == "cellumi_1", ]
  expect_equal(nrow(res_1), 2)
  expect_equal(sort(res_1$sample), c("SampleA", "SampleB"))

  # Check the row for cellumi_2
  res_2 <- result[cell_umi == "cellumi_2", ]
  expect_equal(nrow(res_2), 1)
  expect_equal(res_2$sample, "SampleA")
})
