#' Remove contaminating reads from raw FASTQ files
#'
#' @description
#' Writes cleaned copies of each sample's FASTQ files, leaving out the reads
#' listed by [getReadsToRemove()]. Files are streamed in chunks, so large
#' FASTQs do not need to fit in memory. All files of a sample (R1, R2, I1,
#' ...) are filtered by read name, so mates stay in sync. The cleaned files
#' can be fed back into `cellranger vdj`.
#'
#' Read names are matched on the part of the FASTQ header before the first
#' space, which is the `QNAME` Cell Ranger writes to the BAM.
#'
#' @param reads_to_remove A data.frame with columns `sample` and `read_id`,
#'   as returned by [getReadsToRemove()].
#' @param fastq_dir Directory containing one sub-directory of FASTQ files per
#'   sample. Sub-directory names must match the sample names.
#' @param output_dir Directory to write cleaned FASTQ files to. A
#'   sub-directory is created for each sample.
#' @param pattern Regular expression used to find FASTQ files.
#' @param yield_size Number of reads processed per chunk.
#'
#' @return Invisibly, a [data.table::data.table] with columns `sample`,
#'   `file`, `reads_in` and `reads_out`.
#'
#' @seealso [getReadsToRemove()], [runDecontamination()]
#' @export
#' @examples
#' ex <- loadExampleData()
#' cell_umis <- extractCellUMIs(ex$bams)
#' removals <- resolveContaminants(identifyContaminants(cell_umis))
#' to_remove <- getReadsToRemove(removals, cell_umis)
#' out <- filterFastqs(to_remove, ex$fastq_dir, tempfile("clean_fastq_"))
#' out
filterFastqs <- function(reads_to_remove, fastq_dir, output_dir,
                         pattern = "\\.f(ast)?q(\\.gz)?$",
                         yield_size = 1e6) {
    .checkCols(reads_to_remove, c("sample", "read_id"), "reads_to_remove")
    if (!dir.exists(fastq_dir)) {
        stop("`fastq_dir` does not exist: ", fastq_dir, call. = FALSE)
    }
    samples <- list.dirs(fastq_dir, recursive = FALSE, full.names = FALSE)
    if (length(samples) == 0) {
        stop("No sample directories found in `fastq_dir`.", call. = FALSE)
    }
    unknown <- setdiff(unique(reads_to_remove$sample), samples)
    if (length(unknown) > 0) {
        warning("No FASTQ directory for sample(s): ",
                paste(unknown, collapse = ", "), call. = FALSE)
    }
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    rm_dt <- as.data.table(reads_to_remove)
    res <- lapply(samples, function(s) {
        in_dir <- file.path(fastq_dir, s)
        out_dir <- file.path(output_dir, s)
        dir.create(out_dir, showWarnings = FALSE)
        files <- list.files(in_dir, pattern = pattern, full.names = TRUE)
        drop <- rm_dt[sample == s, read_id]
        rbindlist(lapply(files, function(f) {
            out_f <- file.path(out_dir, sub("\\.gz$", "", basename(f)))
            out_f <- paste0(out_f, ".gz")
            n <- .filterOneFastq(f, out_f, drop, yield_size)
            data.table(sample = s, file = out_f, reads_in = n[1],
                       reads_out = n[2])
        }))
    })
    invisible(rbindlist(res))
}

.filterOneFastq <- function(infile, outfile, drop, yield_size) {
    if (file.exists(outfile)) unlink(outfile)
    strm <- ShortRead::FastqStreamer(infile, n = yield_size)
    on.exit(close(strm), add = TRUE)
    n_in <- 0L
    n_out <- 0L
    repeat {
        fq <- ShortRead::yield(strm)
        if (length(fq) == 0) break
        ids <- sub(" .*$", "", as.character(ShortRead::id(fq)))
        keep <- !ids %in% drop
        n_in <- n_in + length(fq)
        n_out <- n_out + sum(keep)
        ShortRead::writeFastq(fq[keep], outfile, mode = "a", compress = TRUE)
    }
    if (!file.exists(outfile)) file.create(outfile)
    c(n_in, n_out)
}
