test_that("cleanContigs() removes phantom cells and updates counts", {
    ex <- example_data()
    removals <- resolveContaminants(identifyContaminants(ex$cell_umis))
    raw <- lapply(ex$contigs, read.csv)
    cleaned <- cleanContigs(ex$cell_umis, removals, ex$contigs)
    expect_named(cleaned, c("S1", "S2", "S3"))
    truth <- data.table::as.data.table(ex$truth)

    for (s in names(cleaned)) {
        # every phantom contig (recipient side of a hop) is dropped
        phantom <- unique(truth[recipient_sample == s, contig_id])
        expect_false(any(phantom %in% cleaned[[s]]$contig_id))
        # donors of ambiguous hops keep their contig with fewer UMIs
        amb <- truth[type == "ambiguous" & source_sample == s,
                     .(n = .N), by = contig_id]
        for (i in seq_len(nrow(amb))) {
            before <- raw[[s]]$umis[raw[[s]]$contig_id == amb$contig_id[i]]
            after <- cleaned[[s]]$umis[cleaned[[s]]$contig_id ==
                                           amb$contig_id[i]]
            expect_equal(after, before - amb$n[i])
        }
        # untouched contigs are unchanged
        untouched <- cleaned[[s]][cleaned[[s]]$vdjhopper_umis_removed == 0, ]
        m <- match(untouched$contig_id, raw[[s]]$contig_id)
        expect_equal(untouched$umis, raw[[s]]$umis[m])
        expect_equal(untouched$reads, raw[[s]]$reads[m])
    }
})

test_that("cleanContigs() accepts several input forms and writes files", {
    ex <- example_data()
    removals <- resolveContaminants(identifyContaminants(ex$cell_umis))
    a <- cleanContigs(ex$cell_umis, removals, ex$contigs)
    b <- cleanContigs(ex$cell_umis, removals, ex$vdj_dir)
    c <- cleanContigs(ex$cell_umis, removals, lapply(ex$contigs, read.csv))
    expect_equal(vapply(a, nrow, 1L), vapply(b, nrow, 1L))
    expect_equal(vapply(a, nrow, 1L), vapply(c, nrow, 1L))
    out <- tempfile()
    cleanContigs(ex$cell_umis, removals, ex$contigs, output_dir = out)
    f <- file.path(out, "S1", "filtered_contig_annotations.csv")
    expect_true(file.exists(f))
    expect_equal(nrow(read.csv(f)), nrow(a$S1))
})

test_that("cleanContigs() with no removals is a no-op", {
    ex <- example_data()
    none <- resolveContaminants(identifyContaminants(ex$cell_umis))[0]
    res <- cleanContigs(ex$cell_umis, none, ex$contigs)
    raw <- lapply(ex$contigs, read.csv)
    expect_equal(vapply(res, nrow, 1L), vapply(raw, nrow, 1L))
    expect_error(cleanContigs(ex$cell_umis, none, ex$contigs, min_umis = -1),
                 "min_umis")
    expect_error(cleanContigs(ex$cell_umis, none, list(read.csv(
        ex$contigs[1]))), "named list")
})

test_that("cleaned contigs work with scRepertoire", {
    skip_if_not_installed("scRepertoire")
    ex <- example_data()
    res <- ex$res
    shared_clones <- function(cl) {
        ct <- unlist(lapply(cl, function(d) unique(d$CTstrict)))
        sum(table(ct) > 1)
    }
    raw <- scRepertoire::combineTCR(res$contigs_raw,
                                    samples = names(res$contigs_raw))
    cln <- scRepertoire::combineTCR(res$contigs, samples = names(res$contigs))
    expect_gt(shared_clones(raw), 0)
    expect_equal(shared_clones(cln), 0)
    tmp <- tempfile()
    cleanContigs(ex$cell_umis, res$removals, ex$contigs, output_dir = tmp)
    loaded <- scRepertoire::loadContigs(tmp, format = "10X")
    expect_length(loaded, 3)
})
