test_that("extractCellUMIs() reads tags and contigs from BAMs", {
    ex <- example_data()
    cu <- ex$cell_umis
    expect_s3_class(cu, "data.table")
    expect_named(cu, c("read_id", "cell_barcode", "umi_seq", "contig_id",
                       "sample"))
    expect_setequal(unique(cu$sample), c("S1", "S2", "S3"))
    expect_false(anyNA(cu$cell_barcode))
    expect_false(anyNA(cu$umi_seq))
    # each read name once per sample (secondary alignments excluded)
    expect_false(anyDuplicated(cu[, .(sample, read_id)]) > 0)
    # unmapped reads are kept with NA contig
    expect_equal(sum(is.na(cu$contig_id)), 45)
})

test_that("extractCellUMIs() accepts directories, vectors and BamFileList", {
    ex <- example_data()
    from_dir <- extractCellUMIs(ex$vdj_dir)
    from_bfl <- extractCellUMIs(Rsamtools::BamFileList(ex$bams))
    small <- extractCellUMIs(ex$bams, yield_size = 500)
    data.table::setorder(from_dir, sample, read_id)
    data.table::setorder(from_bfl, sample, read_id)
    data.table::setorder(small, sample, read_id)
    ref <- data.table::copy(ex$cell_umis)
    data.table::setorder(ref, sample, read_id)
    expect_equal(from_dir, ref, ignore_attr = TRUE)
    expect_equal(from_bfl, ref, ignore_attr = TRUE)
    expect_equal(small, ref, ignore_attr = TRUE)
    unnamed <- extractCellUMIs(unname(ex$bams[1]))
    expect_identical(unique(unnamed$sample), "S1")
})

test_that("extractCellUMIs() validates input", {
    expect_error(extractCellUMIs(1), "must be")
    expect_error(extractCellUMIs("/no/such/file.bam"), "not found")
    empty <- tempfile()
    dir.create(empty)
    expect_error(extractCellUMIs(empty), "No sample directories")
    dir.create(file.path(empty, "S1"))
    expect_error(extractCellUMIs(empty), "all_contig.bam")
    ex <- example_data()
    expect_error(extractCellUMIs(c(A = ex$bams[[1]], A = ex$bams[[2]])),
                 "unique")
})
