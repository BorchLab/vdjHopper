# Shared fixtures built from the synthetic example data (computed once)
.fixture_cache <- new.env(parent = emptyenv())

example_data <- function() {
    if (is.null(.fixture_cache$ex)) {
        ex <- loadExampleData()
        ex$cell_umis <- extractCellUMIs(ex$bams)
        ex$res <- runDecontamination(ex$vdj_dir, verbose = FALSE)
        .fixture_cache$ex <- ex
    }
    .fixture_cache$ex
}

expected_removals <- function(truth) {
    truth <- data.table::as.data.table(truth)
    unique(rbind(
        truth[, .(sample = recipient_sample, cell_umi)],
        truth[expected_removal == "both", .(sample = source_sample, cell_umi)]
    ))
}
