.checkExec <- function(exec) {
    if (!nzchar(Sys.which(exec))) {
        stop("`", exec, "` was not found on the PATH. Install NCBI ",
             "IgBLAST/BLAST+ or supply the full path to the executable.",
             call. = FALSE)
    }
    invisible(TRUE)
}

.run <- function(exec, args, env = character()) {
    status <- system2(exec, args = args, env = env)
    if (!identical(as.integer(status), 0L)) {
        stop("`", exec, "` failed with exit status ", status, ".",
             call. = FALSE)
    }
    invisible(TRUE)
}

#' Build an IgBLAST germline database from IMGT
#'
#' @description
#' Downloads IMGT germline sequences with [immReferent::getIMGT()], writes
#' V/D/J FASTA files with IgBLAST-compatible headers using
#' [immReferent::exportIgBLAST()], and indexes each with `makeblastdb`.
#'
#' IgBLAST also needs the `internal_data/` and `optional_file/` directories
#' that ship with the IgBLAST distribution. Point the `igdata` argument of
#' [runIgBlast()] at the IgBLAST installation directory.
#'
#' @param species Species name understood by [immReferent::getIMGT()], e.g.
#'   `"human"` or `"mouse"`.
#' @param receptor `"tcr"` or `"ig"`.
#' @param outdir Directory to write the database to.
#' @param makeblastdb_exec Path to the `makeblastdb` executable.
#'
#' @return Invisibly, a named character vector of database prefixes (`v`,
#'   `d`, `j`), suitable for the `vdb`, `ddb` and `jdb` arguments of
#'   [runIgBlast()].
#' @seealso [runIgBlast()]
#' @export
#' @examples
#' if (nzchar(Sys.which("makeblastdb")) &&
#'     requireNamespace("immReferent", quietly = TRUE) && interactive()) {
#'     db <- createIgBlastDb("human", "tcr", outdir = tempfile("igdb_"))
#'     db
#' }
createIgBlastDb <- function(species = "human", receptor = c("tcr", "ig"),
                            outdir = ".", makeblastdb_exec = "makeblastdb") {
    receptor <- match.arg(receptor)
    if (!requireNamespace("immReferent", quietly = TRUE)) {
        stop("Package 'immReferent' is required: ",
             "BiocManager::install('immReferent')", call. = FALSE)
    }
    .checkExec(makeblastdb_exec)
    gene <- if (receptor == "tcr") "TCR" else "IG"
    seqs <- immReferent::getIMGT(species = species, gene = gene, type = "NUC",
                                 suppressMessages = TRUE)
    files <- immReferent::exportIgBLAST(seqs, output_dir = outdir,
                                        organism = species,
                                        receptor_type = receptor)
    files <- unlist(files)
    prefixes <- sub("\\.fasta$", "", files)
    for (i in seq_along(files)) {
        .run(makeblastdb_exec, c("-parse_seqids", "-dbtype", "nucl",
                                 "-in", files[i], "-out", prefixes[i]))
    }
    names(prefixes) <- sub("_genes$", "", names(files))
    invisible(prefixes)
}

#' Run IgBLAST on assembled V(D)J contigs
#'
#' @description
#' Runs `igblastn` on contig sequences (such as Cell Ranger's
#' `all_contig.fasta`) and writes AIRR-format output (`-outfmt 19`). The
#' output can be read with [readIgBlast()], converted with [exportTo10x()],
#' or loaded with `scRepertoire::loadContigs(format = "AIRR")` once a
#' `cell_id` column has been added. FASTQ and gzipped inputs are converted
#' to a temporary FASTA first.
#'
#' @param query_file FASTA or FASTQ file (optionally gzipped) of contigs.
#' @param igdata IgBLAST data directory (the `IGDATA` directory containing
#'   `internal_data/` and `optional_file/`).
#' @param out_file Output file. Defaults to `<query>_igblast.tsv` in
#'   [tempdir()].
#' @param organism Organism passed to `-organism`.
#' @param receptor `"tcr"` or `"ig"`.
#' @param vdb,ddb,jdb Germline database prefixes, for example from
#'   [createIgBlastDb()]. They default to
#'   `<igdata>/database/<organism>_<receptor>_<v|d|j>`.
#' @param aux_file Auxiliary J-gene annotation file. Defaults to
#'   `<igdata>/optional_file/<organism>_gl.aux` when that file exists.
#' @param nproc Number of threads.
#' @param igblast_exec Path to the `igblastn` executable.
#' @param extra_args Additional command-line arguments for `igblastn`.
#'
#' @return The path to the AIRR TSV output, invisibly.
#' @seealso [createIgBlastDb()], [readIgBlast()], [exportTo10x()]
#' @export
#' @examples
#' if (nzchar(Sys.which("igblastn")) && nzchar(Sys.getenv("IGDATA"))) {
#'     ex <- loadExampleData()
#'     fa <- file.path(ex$vdj_dir, "S1", "outs", "all_contig.fasta")
#'     out <- runIgBlast(fa, igdata = Sys.getenv("IGDATA"), receptor = "tcr")
#'     head(readIgBlast(out))
#' }
runIgBlast <- function(query_file, igdata, out_file = NULL,
                       organism = "human", receptor = c("tcr", "ig"),
                       vdb = NULL, ddb = NULL, jdb = NULL, aux_file = NULL,
                       nproc = 1, igblast_exec = "igblastn",
                       extra_args = character()) {
    receptor <- match.arg(receptor)
    .checkExec(igblast_exec)
    if (!file.exists(query_file)) {
        stop("`query_file` not found: ", query_file, call. = FALSE)
    }
    if (!dir.exists(igdata)) {
        stop("`igdata` directory not found: ", igdata, call. = FALSE)
    }
    fasta <- .asPlainFasta(query_file)
    if (is.null(out_file)) {
        stem <- sub("\\.(fa|fasta|fq|fastq)(\\.gz)?$", "",
                    basename(query_file))
        out_file <- file.path(tempdir(), paste0(stem, "_igblast.tsv"))
    }
    db <- file.path(igdata, "database",
                    paste0(organism, "_", receptor, "_"))
    if (is.null(vdb)) vdb <- paste0(db, "v")
    if (is.null(ddb)) ddb <- paste0(db, "d")
    if (is.null(jdb)) jdb <- paste0(db, "j")
    if (is.null(aux_file)) {
        aux <- file.path(igdata, "optional_file",
                         paste0(organism, "_gl.aux"))
        if (file.exists(aux)) aux_file <- aux
    }
    args <- c("-query", fasta, "-out", out_file,
              "-organism", organism,
              "-ig_seqtype", if (receptor == "tcr") "TCR" else "Ig",
              "-germline_db_V", vdb, "-germline_db_D", ddb,
              "-germline_db_J", jdb,
              "-outfmt", "19", "-num_threads", nproc)
    if (!is.null(aux_file)) args <- c(args, "-auxiliary_data", aux_file)
    args <- c(args, extra_args)
    message("Running IgBLAST on ", basename(query_file), "...")
    .run(igblast_exec, args,
         env = paste0("IGDATA=", shQuote(normalizePath(igdata))))
    invisible(out_file)
}

# Return a path to an uncompressed FASTA version of `path`
.asPlainFasta <- function(path) {
    first <- readLines(path, n = 1)
    is_gz <- grepl("\\.gz$", path)
    if (startsWith(first, ">") && !is_gz) return(path)
    out <- tempfile(fileext = ".fasta")
    if (startsWith(first, "@")) {
        fq <- ShortRead::readFastq(path)
        ShortRead::writeFasta(fq, out)
    } else {
        writeLines(readLines(path), out)
    }
    out
}

#' Read IgBLAST AIRR output
#'
#' @param file Path to an IgBLAST output file written with `-outfmt 19`
#'   (AIRR rearrangement TSV).
#'
#' @return A data.frame with one row per query sequence and the AIRR
#'   columns written by IgBLAST (`sequence_id`, `locus`, `v_call`,
#'   `junction_aa`, ...). Empty strings are read as `NA`.
#' @seealso [runIgBlast()], [exportTo10x()]
#' @export
#' @examples
#' airr <- data.frame(sequence_id = "AAAC-1_contig_1", locus = "TRB",
#'                    v_call = "TRBV20-1*01", junction_aa = "CSARDF")
#' f <- tempfile(fileext = ".tsv")
#' write.table(airr, f, sep = "\t", row.names = FALSE, quote = FALSE)
#' readIgBlast(f)
readIgBlast <- function(file) {
    if (!file.exists(file)) {
        stop("File not found: ", file, call. = FALSE)
    }
    as.data.frame(fread(file, sep = "\t", na.strings = "", quote = ""))
}
