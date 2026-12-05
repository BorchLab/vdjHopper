test_that("filterFastqs() drops exactly the listed reads from R1 and R2", {
    ex <- example_data()
    to_rm <- ex$res$reads_to_remove
    out_dir <- tempfile("clean_fq_")
    res <- filterFastqs(to_rm, ex$fastq_dir, out_dir)
    expect_s3_class(res, "data.table")
    expect_equal(nrow(res), 6)
    expect_true(all(file.exists(res$file)))
    n_rm <- to_rm[, .N, by = sample]
    for (s in n_rm$sample) {
        r <- res[sample == s]
        expect_true(all(r$reads_in - r$reads_out == n_rm[sample == s, N]))
    }
    r1 <- ShortRead::readFastq(res[sample == "S2"]$file[1])
    ids <- sub(" .*$", "", as.character(ShortRead::id(r1)))
    expect_false(any(ids %in% to_rm[sample == "S2", read_id]))
})

test_that("filterFastqs() copies clean samples and validates input", {
    ex <- example_data()
    none <- data.frame(sample = character(), read_id = character())
    res <- filterFastqs(none, ex$fastq_dir, tempfile())
    expect_true(all(res$reads_in == res$reads_out))
    expect_error(filterFastqs(none, "/no/such/dir", tempfile()),
                 "does not exist")
    expect_error(filterFastqs(data.frame(x = 1), ex$fastq_dir, tempfile()),
                 "missing required")
    expect_warning(filterFastqs(data.frame(sample = "S9", read_id = "x"),
                                ex$fastq_dir, tempfile()), "S9")
})
