mk <- function(cell_umi, sample, n_reads) {
    data.frame(cell_umi = cell_umi, sample = sample, n_reads = n_reads)
}

test_that("dominant sample is kept when above threshold", {
    res <- resolveContaminants(mk("u", c("A", "B"), c(2, 8)), 0.8)
    expect_equal(res$sample, "A")
    expect_equal(res$source_sample, "B")
    expect_equal(res$frac, 0.2)
})

test_that("ambiguous cellUMIs are removed everywhere", {
    res <- resolveContaminants(mk("u", c("A", "B"), c(3, 4)), 0.8)
    expect_setequal(res$sample, c("A", "B"))
    expect_true(all(is.na(res$source_sample)))
})

test_that("ties are removed from all samples even with a low threshold", {
    res <- resolveContaminants(mk("u", c("A", "B"), c(5, 5)), 0.5)
    expect_setequal(res$sample, c("A", "B"))
})

test_that("threshold boundaries are inclusive", {
    expect_equal(nrow(resolveContaminants(mk("u", c("A", "B"), c(8, 2)),
                                          0.8)), 1)
    expect_equal(nrow(resolveContaminants(mk("u", c("A", "B"), c(8, 2)),
                                          0)), 1)
    expect_equal(nrow(resolveContaminants(mk("u", c("A", "B"), c(8, 2)),
                                          1)), 2)
})

test_that("resolution matches ground truth on the example data", {
    ex <- example_data()
    res <- resolveContaminants(identifyContaminants(ex$cell_umis), 0.8)
    exp <- expected_removals(ex$truth)
    expect_equal(nrow(res), nrow(exp))
    expect_equal(nrow(data.table::fsetdiff(res[, .(sample, cell_umi)], exp)),
                 0)
})

test_that("resolveContaminants() validates input", {
    expect_error(resolveContaminants(mk("u", "A", 1), 2), "between 0 and 1")
    expect_error(resolveContaminants(mk("u", "A", 1), "a"), "between 0 and 1")
    expect_error(resolveContaminants(data.frame(x = 1)), "missing required")
    empty <- resolveContaminants(mk("u", "A", 1)[0, ])
    expect_equal(nrow(empty), 0)
    expect_named(empty, c("sample", "cell_umi", "source_sample", "frac"))
})
