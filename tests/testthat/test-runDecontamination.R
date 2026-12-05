test_that("runDecontamination() returns a complete result", {
    ex <- example_data()
    res <- ex$res
    expect_s3_class(res, "vdjHopperResult")
    expect_named(res, c("cell_umi_counts", "contaminants", "removals",
                        "reads_to_remove", "contigs_raw", "contigs", "fastq",
                        "parameters"))
    exp <- expected_removals(ex$truth)
    expect_equal(nrow(res$removals), nrow(exp))
    expect_output(print(res), "vdjHopperResult")
    expect_null(res$fastq)
})

test_that("runDecontamination() writes FASTQs and contigs on request", {
    ex <- example_data()
    out <- tempfile()
    res <- runDecontamination(ex$bams, contigs = ex$contigs,
                              fastq_dir = ex$fastq_dir, output_dir = out,
                              verbose = FALSE)
    expect_equal(nrow(res$fastq), 6)
    expect_true(file.exists(file.path(out, "contigs", "S1",
                                      "filtered_contig_annotations.csv")))
    expect_true(dir.exists(file.path(out, "cleaned_fastqs", "S3")))
    expect_error(runDecontamination(ex$bams, fastq_dir = ex$fastq_dir,
                                    verbose = FALSE), "output_dir")
})

test_that("runDecontamination() handles BAMs without contigs or hopping", {
    ex <- example_data()
    res <- runDecontamination(ex$bams[1], verbose = FALSE)
    expect_equal(nrow(res$removals), 0)
    expect_null(res$contigs)
    s <- summarizeContamination(res)
    expect_equal(s$n_reads_removed, 0)
    expect_true(is.na(s$n_contigs))
    expect_equal(sum(hoppingMatrix(res)), 0)
    hop <- getCellHopping(res)
    expect_true(all(hop$n_umis_removed == 0))
    expect_s3_class(plotSwapFraction(res), "ggplot")
})
