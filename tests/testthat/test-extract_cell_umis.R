context("Extracting Cell UMIs")

test_that("extract_cell_umis errors on invalid input", {
  # Test that the function stops if the directory does not exist
  expect_error(
    extract_cell_umis(vdj_dir = "/a/path/that/does/not/exist"),
    "The specified vdj_dir does not exist."
  )

  # Create a temporary empty directory to test the "no samples" case
  temp_dir <- tempfile()
  dir.create(temp_dir)

  expect_error(
    extract_cell_umis(vdj_dir = temp_dir),
    "No sample directories found in the specified vdj_dir."
  )

  # Clean up the temporary directory
  unlink(temp_dir, recursive = TRUE)
})

# NOTE: A full test for this function would require creating a temporary
# directory structure and a small, valid BAM file. This is beyond the scope
# of what can be done automatically here. The test above checks the basic
# input validation.
