library(testthat)
library(vdjHopper)

test_that("readIgBlast reads AIRR format correctly", {
  # Create a path to the sample file
  sample_file <- "sample_igblast_airr.tsv"

  # Call the function
  df <- readIgBlast(sample_file)

  # Check the dimensions of the data frame
  expect_equal(nrow(df), 2)
  expect_equal(ncol(df), 3)

  # Check the column names
  expect_equal(colnames(df), c("sequence_id", "sequence", "locus"))

  # Check the content of the data frame
  expect_equal(df$sequence_id, c("seq1", "seq2"))
  expect_equal(df$sequence, c("ATGC", "GCTA"))
  expect_equal(df$locus, c("IGH", "IGK"))
})
