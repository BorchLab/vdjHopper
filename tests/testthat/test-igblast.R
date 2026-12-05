airr_example <- function() {
    data.frame(
        sequence_id = c("AAAC-1_contig_1", "AAAC-1_contig_2",
                        "GGGT-1_contig_1"),
        sequence = c("ACGTACGT", "ACGT", "ACG"),
        locus = c("TRB", "TRA", "TRB"),
        v_call = c("TRBV20-1*01,TRBV20-1*02", "TRAV29/DV5*01", "TRBV2*01"),
        d_call = c("TRBD1*01", "", ""),
        j_call = c("TRBJ1-4*01", "TRAJ49*01", "TRBJ2-1*01"),
        c_call = "",
        productive = c("T", "T", "F"),
        complete_vdj = c("T", "F", "T"),
        junction = c("TGCAGT", "TGTGCA", ""),
        junction_aa = c("CSASKF", "CAAIF", ""),
        cdr3_aa = c("SASK", "AAI", "")
    )
}

test_that("readIgBlast() reads AIRR TSV", {
    f <- tempfile(fileext = ".tsv")
    utils::write.table(airr_example(), f, sep = "\t", row.names = FALSE,
                       quote = FALSE)
    df <- readIgBlast(f)
    expect_s3_class(df, "data.frame")
    expect_equal(nrow(df), 3)
    expect_true(is.na(df$d_call[2]))
    expect_error(readIgBlast("/no/such/file"), "not found")
})

test_that("exportTo10x() uses junction for CDR3 and 10x conventions", {
    out <- exportTo10x(airr_example())
    expect_equal(out$barcode, c("AAAC-1", "AAAC-1", "GGGT-1"))
    expect_equal(out$cdr3, c("CSASKF", "CAAIF", "None"))
    expect_equal(out$cdr3_nt[1], "TGCAGT")
    expect_equal(out$v_gene[1], "TRBV20-1")
    expect_equal(out$d_gene[2], "None")
    expect_equal(out$productive, c(TRUE, TRUE, FALSE))
    expect_equal(out$high_confidence, c(TRUE, FALSE, FALSE))
    expect_equal(out$raw_clonotype_id[1], out$raw_clonotype_id[2])
    expect_true(is.na(out$raw_clonotype_id[3]))
    expect_equal(out$length, c(8L, 4L, 3L))
})

test_that("exportTo10x() merges counts from Cell Ranger contigs", {
    ctg <- data.frame(contig_id = c("AAAC-1_contig_1", "AAAC-1_contig_2"),
                      reads = c(100, 50), umis = c(5, 3),
                      is_cell = "True", high_confidence = "False")
    f <- tempfile(fileext = ".csv")
    out <- exportTo10x(airr_example(), contigs = ctg, output_file = f)
    expect_equal(out$umis, c(5, 3, NA))
    expect_equal(out$high_confidence[1:2], c(FALSE, FALSE))
    expect_true(file.exists(f))
    expect_error(exportTo10x(data.frame(x = 1)), "missing required")
})

test_that("IgBLAST wrappers fail clearly without executables", {
    skip_if(nzchar(Sys.which("igblastn")))
    expect_error(runIgBlast("x.fasta", igdata = tempdir()), "not found on")
    skip_if(nzchar(Sys.which("makeblastdb")))
    skip_if_not_installed("immReferent")
    expect_error(createIgBlastDb(outdir = tempfile()), "not found on")
})

test_that("FASTQ and gzipped queries are converted to plain FASTA", {
    ex <- example_data()
    fq <- file.path(ex$fastq_dir, "S1", "S1_S1_L001_R2_001.fastq.gz")
    fa <- vdjHopper:::.asPlainFasta(fq)
    expect_true(startsWith(readLines(fa, n = 1), ">"))
    plain <- file.path(ex$vdj_dir, "S1", "outs", "all_contig.fasta")
    expect_identical(vdjHopper:::.asPlainFasta(plain), plain)
})

test_that("runIgBlast() runs end to end when IgBLAST is available", {
    skip_if_not(nzchar(Sys.which("igblastn")) && nzchar(Sys.getenv("IGDATA")))
    ex <- example_data()
    fa <- file.path(ex$vdj_dir, "S1", "outs", "all_contig.fasta")
    out <- runIgBlast(fa, igdata = Sys.getenv("IGDATA"), receptor = "tcr")
    expect_true(file.exists(out))
    expect_gt(nrow(readIgBlast(out)), 0)
})
