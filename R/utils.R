# Internal helpers --------------------------------------------------------

# Stop unless `x` is a data.frame containing `cols`
.checkCols <- function(x, cols, arg) {
    if (!is.data.frame(x)) {
        stop("`", arg, "` must be a data.frame or data.table.", call. = FALSE)
    }
    missing <- setdiff(cols, colnames(x))
    if (length(missing) > 0) {
        stop("`", arg, "` is missing required column(s): ",
             paste(missing, collapse = ", "), call. = FALSE)
    }
    invisible(TRUE)
}

.checkThreshold <- function(x) {
    if (!is.numeric(x) || length(x) != 1 || is.na(x) || x < 0 || x > 1) {
        stop("`contamination_threshold` must be a single number between ",
             "0 and 1.", call. = FALSE)
    }
    invisible(TRUE)
}

# Coerce 10x / AIRR style logical columns ("True", "T", TRUE, ...)
.asLogical <- function(x) {
    if (is.logical(x)) return(x)
    toupper(as.character(x)) %in% c("TRUE", "T")
}

# Strip allele and secondary calls: "TRAV1-2*01,TRAV1-2*02" -> "TRAV1-2"
.stripAllele <- function(x) {
    x <- sub(",.*$", "", as.character(x))
    sub("\\*.*$", "", x)
}

# Barcode from a 10x contig id: "AAAC...-1_contig_1" -> "AAAC...-1"
.barcodeFromContig <- function(x) {
    sub("_contig_[0-9]+$", "", as.character(x))
}

# Empty-table templates so every step returns a stable schema
.emptyContaminants <- function() {
    data.table(cell_umi = character(), cell_barcode = character(),
               umi_seq = character(), sample = character(),
               n_reads = integer(), n_samples = integer(),
               total_reads = integer(), frac = numeric(),
               sample_counts = character())
}

.emptyRemovals <- function() {
    data.table(sample = character(), cell_umi = character(),
               source_sample = character(), frac = numeric())
}

# Resolve the samples -> BAM mapping for extractCellUMIs()
.resolveBams <- function(input) {
    if (methods::is(input, "BamFileList")) {
        paths <- vapply(as.list(input), function(b) b$path, character(1))
        nms <- names(input)
    } else if (methods::is(input, "BamFile")) {
        paths <- input$path
        nms <- NULL
    } else if (is.character(input)) {
        if (length(input) == 1 && dir.exists(input)) {
            sdirs <- list.dirs(input, full.names = TRUE, recursive = FALSE)
            if (length(sdirs) == 0) {
                stop("No sample directories found in `", input, "`.",
                     call. = FALSE)
            }
            paths <- file.path(sdirs, "outs", "all_contig.bam")
            nms <- basename(sdirs)
            found <- file.exists(paths)
            if (!any(found)) {
                stop("No `<sample>/outs/all_contig.bam` files found in `",
                     input, "`.", call. = FALSE)
            }
            if (any(!found)) {
                warning("Skipping sample(s) without outs/all_contig.bam: ",
                        paste(nms[!found], collapse = ", "), call. = FALSE)
            }
            paths <- paths[found]
            nms <- nms[found]
        } else {
            paths <- unname(input)
            nms <- names(input)
        }
    } else {
        stop("`input` must be a Cell Ranger VDJ directory, a character ",
             "vector of BAM files or a BamFileList.", call. = FALSE)
    }
    if (is.null(nms) || any(!nzchar(nms))) {
        nms <- .sampleNameFromPath(paths)
    }
    if (anyDuplicated(nms)) {
        stop("Sample names must be unique: ",
             paste(unique(nms[duplicated(nms)]), collapse = ", "),
             call. = FALSE)
    }
    missing <- !file.exists(paths)
    if (any(missing)) {
        stop("BAM file(s) not found: ", paste(paths[missing], collapse = ", "),
             call. = FALSE)
    }
    stats::setNames(paths, nms)
}

# ".../S1/outs/all_contig.bam" -> "S1"; "x/S1.bam" -> "S1"
.sampleNameFromPath <- function(paths) {
    vapply(paths, function(p) {
        if (basename(dirname(p)) == "outs") {
            basename(dirname(dirname(p)))
        } else {
            sub("\\.[^.]+$", "", basename(p))
        }
    }, character(1), USE.NAMES = FALSE)
}

# Read one contig table (CSV/TSV path or data.frame) as a data.frame
.readContigTable <- function(x) {
    if (is.data.frame(x)) return(as.data.frame(x))
    if (!file.exists(x)) {
        stop("Contig file not found: ", x, call. = FALSE)
    }
    as.data.frame(fread(x, na.strings = c("", "NA")))
}

# Normalize `contigs` input into a named list of data.frames
.resolveContigs <- function(contigs, samples = NULL) {
    if (is.data.frame(contigs)) {
        if (!"sample" %in% colnames(contigs)) {
            stop("A single contig data.frame needs a `sample` column; ",
                 "otherwise pass a named list.", call. = FALSE)
        }
        out <- split(as.data.frame(contigs), contigs$sample)
    } else if (is.list(contigs)) {
        if (is.null(names(contigs)) || any(!nzchar(names(contigs)))) {
            stop("`contigs` must be a named list (names = sample names).",
                 call. = FALSE)
        }
        out <- lapply(contigs, .readContigTable)
    } else if (is.character(contigs)) {
        if (length(contigs) == 1 && dir.exists(contigs)) {
            sdirs <- list.dirs(contigs, full.names = TRUE, recursive = FALSE)
            cand <- lapply(sdirs, function(d) {
                f <- file.path(d, c("outs/filtered_contig_annotations.csv",
                                    "filtered_contig_annotations.csv"))
                f[file.exists(f)][1]
            })
            keep <- !is.na(unlist(cand))
            files <- stats::setNames(unlist(cand)[keep], basename(sdirs)[keep])
            if (length(files) == 0) {
                stop("No filtered_contig_annotations.csv files found in `",
                     contigs, "`.", call. = FALSE)
            }
        } else {
            files <- contigs
            if (is.null(names(files))) {
                names(files) <- .sampleNameFromPath(files)
            }
        }
        out <- lapply(files, .readContigTable)
        names(out) <- names(files)
    } else {
        stop("`contigs` must be a named list of data.frames, file paths, ",
             "or a Cell Ranger VDJ directory.", call. = FALSE)
    }
    if (!is.null(samples)) {
        extra <- setdiff(names(out), samples)
        if (length(extra) > 0) {
            warning("Contigs supplied for sample(s) without BAM data: ",
                    paste(extra, collapse = ", "), call. = FALSE)
        }
    }
    out
}

.msg <- function(verbose, ...) {
    if (isTRUE(verbose)) message(...)
}
