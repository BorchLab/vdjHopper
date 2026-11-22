test_that("identifyContaminants() finds every injected hop", {
    ex <- example_data()
    ct <- identifyContaminants(ex$cell_umis)
    expect_setequal(unique(ct$cell_umi), unique(ex$truth$cell_umi))
    expect_true(all(ct$n_samples == 2))
    expect_equal(ct[, sum(frac), by = cell_umi]$V1,
                 rep(1, data.table::uniqueN(ct$cell_umi)))
})

test_that("barcode collisions with different UMIs are not flagged", {
    ex <- example_data()
    ct <- identifyContaminants(ex$cell_umis)
    shared_bc <- intersect(
        ex$cell_umis[sample == "S1", unique(cell_barcode)],
        ex$cell_umis[sample == "S2", unique(cell_barcode)]
    )
    collisions <- setdiff(shared_bc, ex$truth$cell_barcode)
    expect_length(collisions, 3)
    expect_false(any(ct$cell_barcode %in% collisions))
})

test_that("identifyContaminants() works on small inputs", {
    mock <- data.frame(
        read_id = paste0("r", 1:15),
        cell_barcode = c(rep("AAAC", 10), rep("CCCA", 5)),
        umi_seq = c(rep("CCT", 5), rep("GGT", 3), rep("TTA", 2),
                    rep("GGT", 4), "AAA"),
        sample = c(rep("A", 10), rep("B", 5))
    )
    mock$cell_barcode[6:8] <- "CCCA"
    res <- identifyContaminants(mock)
    expect_equal(unique(res$cell_umi), "CCCA_GGT")
    expect_equal(res$n_reads, c(4L, 3L))
    expect_equal(unique(res$sample_counts), "B=4:A=3")

    clean <- identifyContaminants(mock[mock$sample == "A", ])
    expect_equal(nrow(clean), 0)
    expect_named(clean, names(res))
    expect_error(identifyContaminants(mock[, 1:2]), "missing required")
    expect_error(identifyContaminants("x"), "data.frame")
})
