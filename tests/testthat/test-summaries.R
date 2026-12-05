test_that("summarizeContamination() reports per-sample totals", {
    ex <- example_data()
    s <- summarizeContamination(ex$res)
    expect_equal(s$sample, c("S1", "S2", "S3"))
    expect_equal(sum(s$n_reads_removed), nrow(ex$res$reads_to_remove))
    expect_equal(s$n_cells_lost, c(6L, 6L, 6L))
    expect_true(all(s$pct_reads_removed > 0 & s$pct_reads_removed < 100))
    expect_error(summarizeContamination(list()), "runDecontamination")
})

test_that("hoppingMatrix() reflects the injected direction of hopping", {
    ex <- example_data()
    m <- hoppingMatrix(ex$res)
    truth <- data.table::as.data.table(ex$truth)[type == "resolvable"]
    exp <- truth[, .N, by = .(source_sample, recipient_sample)]
    for (i in seq_len(nrow(exp))) {
        expect_equal(m[exp$source_sample[i], exp$recipient_sample[i]],
                     exp$N[i])
    }
    expect_equal(sum(m), nrow(truth))
    expect_equal(sum(diag(m)), 0)
    r <- hoppingMatrix(ex$res, value = "reads")
    expect_equal(sum(r), sum(truth$recipient_reads))
})

test_that("getCellHopping() flags phantom cells with scRepertoire keys", {
    ex <- example_data()
    hop <- getCellHopping(ex$res)
    expect_equal(rownames(hop), hop$barcode)
    expect_true(all(startsWith(hop$barcode, paste0(hop$sample, "_"))))
    expect_equal(sum(hop$all_contigs_removed), 18)
    phantom <- hop[hop$all_contigs_removed, ]
    # unmapped reads can add a few un-hopped UMIs to a phantom barcode
    expect_true(all(phantom$n_umis_removed > 0))
    expect_true(all(hop$frac_removed >= 0 & hop$frac_removed <= 1))
})

test_that("plots return ggplot objects", {
    ex <- example_data()
    expect_s3_class(plotHoppingMatrix(ex$res), "ggplot")
    expect_s3_class(plotHoppingMatrix(ex$res, "reads"), "ggplot")
    expect_s3_class(plotSwapFraction(ex$res), "ggplot")
    expect_s3_class(plotSwapFraction(ex$res, threshold = 0.6), "ggplot")
    expect_s3_class(plotContaminationSummary(ex$res), "ggplot")
})
