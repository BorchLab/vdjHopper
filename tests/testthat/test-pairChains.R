tcr <- function(barcode, chain, v, cdr3) {
    data.frame(barcode = barcode, contig_id = paste0(barcode, "_contig_",
                                                     seq_along(barcode)),
               chain = chain, v_gene = v, cdr3 = cdr3, productive = "True",
               reads = 10, umis = 2)
}

test_that("pairChains() imputes only with support", {
    df <- tcr(
        barcode = c("c1", "c1", "c2", "c2", "c3", "c4", "c5", "c5", "c5"),
        chain = c("TRA", "TRB", "TRA", "TRB", "TRB", "TRB", "TRA", "TRA",
                  "TRB"),
        v = c("TRAV1*01", "TRBV1", "TRAV1", "TRBV1*02", "TRBV1", "TRBV9",
              "TRAV2", "TRAV3", "TRBV2"),
        cdr3 = c("CAAF", "CBBF", "CAAF", "CBBF", "CBBF", "CZZF", "CXF",
                 "CYF", "CWF")
    )
    p <- pairChains(df)
    expect_named(p, c("sample", "barcode", "chain1", "chain2", "status",
                      "imputed", "posterior", "support"))
    expect_equal(p[barcode == "c1", status], "paired")
    # c3 has TRB seen paired twice -> imputed with allele-stripped key
    expect_equal(p[barcode == "c3", status], "imputed")
    expect_equal(p[barcode == "c3", chain1], "TRAV1_CAAF")
    expect_equal(p[barcode == "c3", support], 2L)
    # c4's TRB was never seen paired -> stays single
    expect_equal(p[barcode == "c4", status], "single")
    expect_true(is.na(p[barcode == "c4", chain1]))
    # c5 has two TRA -> multi, untouched
    expect_equal(p[barcode == "c5", status], "multi")
    # min_support raises the bar
    p3 <- pairChains(df, min_support = 3)
    expect_equal(p3[barcode == "c3", status], "single")
})

test_that("posterior reflects competing partners", {
    df <- tcr(
        barcode = rep(c("a", "b", "c", "d"), each = 2)[-8],
        chain = c("TRA", "TRB", "TRA", "TRB", "TRA", "TRB", "TRB"),
        v = c("V1", "B1", "V1", "B1", "V2", "B1", "B1"),
        cdr3 = c("CA", "CB", "CA", "CB", "CC", "CB", "CB")
    )
    p <- pairChains(df, min_support = 1)
    d <- p[barcode == "d"]
    expect_equal(d$status, "imputed")
    expect_equal(d$chain1, "V1_CA")
    expect_gt(d$posterior, 0.5)
    expect_lt(d$posterior, 1)
    strict <- pairChains(df, min_support = 1, min_posterior = 0.99)
    expect_equal(strict[barcode == "d", status], "single")
})

test_that("pairChains() is deterministic on the example data", {
    ex <- example_data()
    contigs <- lapply(ex$contigs, read.csv)
    p1 <- pairChains(contigs)
    p2 <- pairChains(contigs)
    expect_equal(p1, p2)
    expect_equal(sum(p1$imputed), 3)
    expect_setequal(unique(p1$sample), names(contigs))
})

test_that("pairChains() returns combineTCR-ready contigs", {
    ex <- example_data()
    contigs <- lapply(ex$contigs, read.csv)
    out <- pairChains(contigs, output = "contigs")
    expect_named(out, names(contigs))
    expect_equal(sum(vapply(out, function(d) sum(d$imputed), 1L)), 3)
    added <- do.call(rbind, lapply(out, function(d) d[d$imputed, ]))
    expect_true(all(endsWith(added$contig_id, "_imputed")))
    expect_true(all(added$umis == 0))
    skip_if_not_installed("scRepertoire")
    comb <- scRepertoire::combineTCR(out, samples = names(out))
    expect_length(comb, 3)
})

test_that("pairChains() reads AIRR input and BCR loci", {
    airr <- data.frame(
        sequence_id = c("x-1_contig_1", "x-1_contig_2", "y-1_contig_1",
                        "y-1_contig_2", "z-1_contig_1"),
        locus = c("IGH", "IGK", "IGH", "IGK", "IGK"),
        v_call = c("IGHV1-2*01", "IGKV1*01", "IGHV1-2*02", "IGKV1*01",
                   "IGKV1*01"),
        junction_aa = c("CARF", "CQQF", "CARF", "CQQF", "CQQF"),
        productive = "T"
    )
    p <- pairChains(airr, chain_type = "BCR")
    expect_equal(p[barcode == "z-1", status], "imputed")
    expect_equal(p[barcode == "z-1", chain1], "IGHV1-2_CARF")
    f <- tempfile(fileext = ".tsv")
    data.table::fwrite(airr, f, sep = "\t")
    expect_equal(pairChains(f, chain_type = "BCR")$status, p$status)
    expect_error(pairChains(data.frame(x = 1)), "need")
    expect_error(pairChains(1), "must be")
})
