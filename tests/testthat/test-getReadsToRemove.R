test_that("getReadsToRemove() maps cellUMIs to read names", {
    cu <- data.frame(
        read_id = paste0("read", 1:8),
        cell_barcode = "BC",
        umi_seq = c("u1", "u1", "u1", "u2", "u2", "u3", "u3", "u3"),
        sample = c("A", "A", "B", "A", "B", "C", "A", "B")
    )
    rm <- data.frame(sample = c("A", "B", "A"),
                     cell_umi = c("BC_u1", "BC_u1", "BC_u2"))
    res <- getReadsToRemove(rm, cu)
    expect_setequal(res$read_id, c("read1", "read2", "read3", "read4"))
    expect_setequal(res[sample == "A", read_id], c("read1", "read2", "read4"))
    expect_equal(res[sample == "B", read_id], "read3")
})

test_that("getReadsToRemove() handles empty and bad input", {
    cu <- data.frame(read_id = "r", cell_barcode = "B", umi_seq = "U",
                     sample = "A")
    empty <- getReadsToRemove(data.frame(sample = character(),
                                         cell_umi = character()), cu)
    expect_equal(nrow(empty), 0)
    expect_error(getReadsToRemove(data.frame(x = 1), cu), "missing required")
    expect_error(getReadsToRemove(data.frame(sample = "A", cell_umi = "B_U"),
                                  data.frame(x = 1)), "missing required")
})
