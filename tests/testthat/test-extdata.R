library(testthat)
library(vdjHopper)

test_that("load_extdata() creates the expected directory structure and files", {
  # Call the function to set up the data in a temporary directory
  temp_data_paths <- load_extdata()

  # The base temporary directory created by the function
  base_temp_dir <- dirname(temp_data_paths$vdj_dir)

  # 1. Check that the returned paths exist
  expect_true(dir.exists(temp_data_paths$vdj_dir))
  expect_true(dir.exists(temp_data_paths$fastq_dir))

  # 2. Check for the specific subdirectory structure
  expected_vdj_outs_path <- file.path(temp_data_paths$vdj_dir, "sample1", "outs")
  expected_fastq_sample_path <- file.path(temp_data_paths$fastq_dir, "sample1")

  expect_true(dir.exists(expected_vdj_outs_path))
  expect_true(dir.exists(expected_fastq_sample_path))

  # 3. Check that the files have been copied correctly
  expected_files <- c(
    file.path(expected_vdj_outs_path, "all_contig_annotations.csv.gz"),
    file.path(expected_vdj_outs_path, "all_contig.fasta.gz"),
    file.path(expected_fastq_sample_path, "all_contig.fastq.gz")
  )

  for (f in expected_files) {
    expect_true(file.exists(f), label = paste("File should exist:", f))
    # Check that the files are not empty
    expect_gt(file.info(f)$size, 0, label = paste("File should not be empty:", f))
  }

  # 4. Clean up the temporary directory
  unlink(base_temp_dir, recursive = TRUE)

  # Verify cleanup
  expect_false(dir.exists(base_temp_dir))
})
