# IgBLAST R Functions
#
# This script provides a set of R functions to download and manage
# reference databases for IgBLAST, and to run IgBLAST for V(D)J sequence
# annotation.
#
# Author: Jules
#
# Dependencies:
#   - R packages: rvest, httr
#   - External tools: NCBI BLAST+ (for makeblastdb and igblastn/igblastp)
#

# Helper function to check for command line executable
.checkExec <- function(exec) {
    if (Sys.which(exec) == "") {
        stop(exec, " not found in PATH. Please install it or provide the full path.")
    }
}

# Helper function to clean IMGT FASTA headers
# Takes the second field of the |-delimited header, like clean_imgtdb.py
.cleanFastaHeaders <- function(infile, outfile) {
    lines <- readLines(infile)
    header_indices <- which(startsWith(lines, ">"))
    for (i in header_indices) {
        header <- lines[i]
        header_content <- substring(header, 2)
        parts <- strsplit(header_content, "|", fixed = TRUE)[[1]]
        if (length(parts) >= 2) {
            lines[i] <- paste0(">", parts[2])
        } else {
            warning(paste("Could not parse header, leaving as is:", header))
        }
    }
    writeLines(lines, outfile)
}

#' @title Download IgBLAST database files
#' @description Downloads database files from the NCBI IgBLAST FTP server. This function
#' replicates the functionality of the provided `download-igblast.sh` script.
#'
#' @param outdir The output directory for downloaded files. Defaults to the
#'   current directory.
#' @param download_all If TRUE, also downloads the legacy internal_data and
#'   optional_file bundles. Defaults to FALSE.
#'
#' @details
#' This function requires the `rvest` and `httr` packages.
#' It creates the necessary subdirectories (`database`, `internal_data`,
#' `optional_file`) within the specified `outdir`.
#'
#' @examples
#' \dontrun{
#' downloadIgBlastDb(outdir = "igblast_db")
#' }
#' @export
downloadIgBlastDb <- function(outdir = ".", download_all = FALSE) {
    if (!requireNamespace("rvest", quietly = TRUE) || !requireNamespace("httr", quietly = TRUE)) {
        stop("The 'rvest' and 'httr' packages are required. Please install them.")
    }

    base_url <- "https://ftp.ncbi.nlm.nih.gov/blast/executables/igblast/release/"

    download_repo <- function(repo_path, dest_path) {
        if (!dir.exists(dest_path)) {
            dir.create(dest_path, recursive = TRUE)
        }
        repo_url <- paste0(base_url, repo_path, "/")
        message("Downloading from ", repo_url)
        tryCatch({
            resp <- httr::RETRY("GET", repo_url, times = 3)
            httr::stop_for_status(resp)
            file_list <- httr::content(resp, "text", encoding="UTF-8") %>%
                rvest::read_html() %>%
                rvest::html_nodes("a") %>%
                rvest::html_attr("href")
            # Filter out directories and parent link
            file_list <- file_list[!grepl("/|PARENTDIR", file_list)]
            file_list <- file_list[!grepl("md5|src", file_list)]

            for (file in file_list) {
                file_url <- paste0(repo_url, file)
                dest_file <- file.path(dest_path, file)
                message(" -> Downloading ", file)
                utils::download.file(file_url, dest_file, quiet = TRUE)
            }
        }, error = function(e) {
            warning("Could not download files from ", repo_url, ". Error: ", e$message)
            return(NULL)
        })
    }

    # Download main database
    db_dir <- file.path(outdir, "database")
    download_repo("database", db_dir)

    # Check and extract
    mouse_tar <- file.path(db_dir, "mouse_gl_VDJ.tar")
    if (file.exists(mouse_tar) && file.size(mouse_tar) > 0) {
        utils::untar(mouse_tar, exdir = db_dir)
    } else {
        warning(mouse_tar, " not found or empty. Download may have failed.")
    }
    rhesus_tar <- file.path(db_dir, "rhesus_monkey_VJ.tar")
    if (file.exists(rhesus_tar) && file.size(rhesus_tar) > 0) {
        utils::untar(rhesus_tar, exdir = db_dir)
    }

    if (download_all) {
        internal_data_dir <- file.path(outdir, "internal_data")
        download_repo("old_internal_data", internal_data_dir)
        if (!file.exists(file.path(internal_data_dir, "human", "human_V.nhr"))) {
            warning("internal_data download may have failed.")
        }

        optional_file_dir <- file.path(outdir, "optional_file")
        download_repo("old_optional_file", optional_file_dir)
        if (!file.exists(file.path(optional_file_dir, "human_gl.aux"))) {
            warning("optional_file download may have failed.")
        }
    }
    message("IgBLAST database download complete.")
}

#' @title Download germlines from the IMGT website
#' @description Downloads germline sequences from the IMGT website for specified species.
#' This function replicates the functionality of `download-imgt.sh`.
#'
#' @param outdir The output directory for downloaded files. Defaults to the
#'   current directory.
#' @param species A character vector of species to download. Supported species are
#'   "human", "mouse", "rat", "rabbit", "rhesus_monkey".
#'
#' @details
#' This function queries the IMGT/GENE-DB and parses the results to extract
#' FASTA sequences. It requires the `rvest` and `httr` packages. It organizes the
#' downloaded files into a directory structure by species. It also creates an
#' `IMGT.yaml` file with metadata about the download.
#'
#' @examples
#' \dontrun{
#' downloadIMGT(outdir = "imgt_germlines", species = c("human", "mouse"))
#' }
#' @export
downloadIMGT <- function(outdir = ".", species = c("human", "mouse", "rat", "rabbit", "rhesus_monkey")) {
    if (!requireNamespace("rvest", quietly = TRUE) || !requireNamespace("httr", quietly = TRUE)) {
        stop("The 'rvest' and 'httr' packages are required. Please install them.")
    }

    species_map <- list(
        human = "Homo+sapiens", mouse = "Mus", rat = "Rattus+norvegicus",
        rabbit = "Oryctolagus+cuniculus", "rhesus_monkey" = "Macaca+mulatta"
    )
    species_replace_map <- list(
        human = "Homo sapiens", mouse = "Mus musculus", rat = "Rattus norvegicus",
        rabbit = "Oryctolagus cuniculus", "rhesus_monkey" = "Macaca mulatta"
    )

    fetch_imgt <- function(url, file_name, species_key) {
        tryCatch({
            resp <- httr::RETRY("GET", url, times = 3, pause_base = 5, pause_cap = 60)
            if (httr::status_code(resp) >= 400) {
                warning("Failed to download ", url, " with status ", httr::status_code(resp))
                return()
            }
            fasta_text <- httr::content(resp, "text", encoding="UTF-8") %>%
                rvest::read_html() %>%
                rvest::html_nodes("pre")

            if (length(fasta_text) < 2) {
                warning("Could not find FASTA content in ", url); return()
            }
            fasta_text <- fasta_text[[2]] %>% rvest::html_text()

            if (nchar(fasta_text) > 0) {
                clean_species_name <- gsub(" ", "_", species_replace_map[[species_key]])
                fasta_text <- gsub(species_replace_map[[species_key]], clean_species_name, fasta_text)
                writeLines(fasta_text, file_name)
            } else {
                warning("Empty FASTA content from ", url)
            }
        }, error = function(e) {
            warning("Error downloading or processing ", url, ": ", e$message)
        })
    }

    for (sp in species) {
        if (!sp %in% names(species_map)) {
            warning("Species '", sp, "' is not supported. Skipping."); next
        }
        message("Downloading ", sp, " repertoires into ", outdir)
        species_query <- species_map[[sp]]

        # Create directories
        dir.create(file.path(outdir, sp, "vdj"), recursive = TRUE)
        dir.create(file.path(outdir, sp, "vdj_aa"), recursive = TRUE)
        dir.create(file.path(outdir, sp, "leader_vexon"), recursive = TRUE)
        dir.create(file.path(outdir, sp, "leader"), recursive = TRUE)
        dir.create(file.path(outdir, sp, "constant"), recursive = TRUE)

        # VDJ Ig/TCR (Nucleotide)
        message("|-- VDJ regions")
        for (chain in c("IGHV", "IGHD", "IGHJ", "IGKV", "IGKJ", "IGLV", "IGLJ",
                       "TRAV", "TRAJ", "TRBV", "TRBD", "TRBJ", "TRDV", "TRDD", "TRDJ", "TRGV", "TRGJ")) {
            url <- paste0("https://www.imgt.org/genedb/GENElect?query=7.1+", chain, "&species=", species_query)
            fname <- file.path(outdir, sp, "vdj", paste0("imgt_", sp, "_", chain, ".fasta"))
            fetch_imgt(url, fname, sp)
        }

        # V Ig/TCR (Amino Acid)
        message("|-- V region amino acids")
        for (chain in c("IGHV", "IGKV", "IGLV", "TRAV", "TRBV", "TRDV", "TRGV")) {
            url <- paste0("https://www.imgt.org/genedb/GENElect?query=7.3+", chain, "&species=", species_query)
            fname <- file.path(outdir, sp, "vdj_aa", paste0("imgt_aa_", sp, "_", chain, ".fasta"))
            fetch_imgt(url, fname, sp)
        }

        # Leader + V-exon Ig/TCR
        message("|-- Spliced leader and V-exon regions")
        for (chain in c("IGHV", "IGKV", "IGLV", "TRAV", "TRBV", "TRDV", "TRGV")) {
            url <- paste0("https://www.imgt.org/genedb/GENElect?query=8.1+", chain, "&species=", species_query, "&IMGTlabel=L-PART1+V-EXON")
            fname <- file.path(outdir, sp, "leader_vexon", paste0("imgt_lv_", sp, "_", chain, ".fasta"))
            fetch_imgt(url, fname, sp)
        }

        # Leader Ig/TCR
        message("|-- Spliced leader regions")
        for (chain in c("IGH", "IGK", "IGL", "TRA", "TRB", "TRG", "TRD")) {
            url <- paste0("https://www.imgt.org/genedb/GENElect?query=8.1+", chain, "V&species=", species_query, "&IMGTlabel=L-PART1+L-PART2")
            fname <- file.path(outdir, sp, "leader", paste0("imgt_", sp, "_", chain, "L.fasta"))
            fetch_imgt(url, fname, sp)
        }

        # Constant Ig/TCR
        message("|-- Spliced constant regions")
        for (chain in c("IGHC", "IGKC", "IGLC", "TRAC", "TRBC", "TRGC", "TRDC")) {
            is_ig_c <- chain %in% c("IGHC", "IGKC", "IGLC")
            query <- if (is_ig_c && chain == "IGHC") "14.1" else if (is_ig_c) "7.5" else "14.1"
            url <- paste0("https://www.imgt.org/genedb/GENElect?query=", query, "+", chain, "&species=", species_query)
            fname <- file.path(outdir, sp, "constant", paste0("imgt_", sp, "_", chain, ".fasta"))
            fetch_imgt(url, fname, sp)
        }
    }

    # Write YAML info file
    info_file <- file.path(outdir, "IMGT.yaml")
    yaml_content <- c("source:  https://www.imgt.org/genedb",
                      paste("date:   ", format(Sys.time(), "%Y.%m.%d")), "species:")
    for(sp in species) yaml_content <- c(yaml_content, paste0("    - ", sp, ":", species_map[[sp]]))
    writeLines(yaml_content, info_file)
    message("IMGT download complete.")
}

#' @title Create IgBLAST database from IMGT germlines
#' @description Converts IMGT germline sequences into a local IgBLAST database. This function
#' replicates the functionality of `imgt2igblast.sh`.
#'
#' @param imgt_dir The input directory containing IMGT germlines, as downloaded
#'   by `downloadIMGT`.
#' @param outdir The output directory for the built database. Defaults to the
#'   current directory.
#' @param species A character vector of species to process. Supported species are
#'   "human" and "mouse".
#' @param makeblastdb_exec The path to the `makeblastdb` executable.
#'
#' @details
#' This function requires NCBI BLAST+ to be installed and `makeblastdb` to be in
#' the system's PATH or its path provided via `makeblastdb_exec`. It first
#' concatenates the relevant FASTA files for each species and gene type, then
#' cleans the FASTA headers, and finally calls `makeblastdb` to create the
#' database.
#'
#' The `clean_imgtdb.py` script from the original files is not provided. This
#' function implements a simple FASTA header cleaning.
#'
#' @examples
#' \dontrun{
#' # First download IMGT data
#' downloadIMGT(outdir = "imgt_germlines", species = "human")
#' # Then create the IgBLAST database
#' createIgBlastDb(imgt_dir = "imgt_germlines", outdir = "igblast_db")
#' }
#' @export
createIgBlastDb <- function(imgt_dir, outdir = ".", species = c("human", "mouse"), makeblastdb_exec = "makeblastdb") {
    .checkExec(makeblastdb_exec)

    db_out_dir <- file.path(outdir, "database")
    if (!dir.exists(db_out_dir)) dir.create(db_out_dir, recursive = TRUE)

    # Create a temporary directory for intermediate fasta files
    temp_fasta_dir <- tempfile(pattern = "imgt2igblast_fasta_")
    dir.create(temp_fasta_dir)
    on.exit(unlink(temp_fasta_dir, recursive = TRUE), add = TRUE)

    for (sp in species) {
        message("Processing ", sp)
        # Process nucleotide sequences
        for (chain in c("IG", "TR")) {
            for (seg in c("V", "D", "J", "C")) {
                src_dir <- if (seg == "C") "constant" else "vdj"

                # Use more explicit regex to match files like IGHV, IGHC, TRAC, etc.
                pattern <- if (seg == "C") {
                    paste0("^imgt_", sp, "_", chain, "[A-Z]C\\.fasta$")
                } else {
                    paste0("^imgt_", sp, "_", chain, "[A-Z]", seg, "\\.fasta$")
                }

                files <- list.files(file.path(imgt_dir, sp, src_dir), pattern = pattern, full.names = TRUE)

                if (length(files) > 0) {
                    outfile_name <- tolower(paste0("imgt_", sp, "_", chain, "_", tolower(seg), ".fasta"))
                    combined_fasta <- file.path(temp_fasta_dir, outfile_name)
                    cleaned_fasta <- file.path(temp_fasta_dir, paste0("cleaned_", outfile_name))

                    # Concatenate and clean headers
                    all_lines <- unlist(lapply(files, readLines))
                    writeLines(all_lines, combined_fasta)
                    .cleanFastaHeaders(combined_fasta, cleaned_fasta)

                    # Make blast DB
                    db_name <- file.path(db_out_dir, tools::file_path_sans_ext(outfile_name))
                    system2(makeblastdb_exec, args = c("-parse_seqids", "-dbtype", "nucl", "-in", cleaned_fasta, "-out", db_name))
                }
            }
        }
        # Process amino acid sequences
        for (chain in c("IG", "TR")) {
            pattern <- paste0("^imgt_aa_", sp, "_", chain, "[A-Z]V\\.fasta$")
            files <- list.files(file.path(imgt_dir, sp, "vdj_aa"), pattern = pattern, full.names = TRUE)

            if (length(files) > 0) {
                outfile_name <- tolower(paste0("imgt_aa_", sp, "_", chain, "_v.fasta"))
                combined_fasta <- file.path(temp_fasta_dir, outfile_name)
                cleaned_fasta <- file.path(temp_fasta_dir, paste0("cleaned_", outfile_name))

                # Concatenate and clean headers
                all_lines <- unlist(lapply(files, readLines))
                writeLines(all_lines, combined_fasta)
                .cleanFastaHeaders(combined_fasta, cleaned_fasta)

                # Make blast DB
                db_name <- file.path(db_out_dir, tools::file_path_sans_ext(outfile_name))
                system2(makeblastdb_exec, args = c("-parse_seqids", "-dbtype", "prot", "-in", cleaned_fasta, "-out", db_name))
            }
        }
    }
    message("IgBLAST database creation complete.")
}

#' @title Run IgBLAST alignment
#' @description A wrapper to run `igblastn` or `igblastp` on a query FASTA file. This
#' function is inspired by `AssignGenes.py`.
#'
#' @param query_file Path to the input sequence file in FASTA or FASTQ format.
#'   If FASTQ, it will be converted to FASTA automatically.
#' @param out_file Path to the output file. If NULL, a name is generated from
#'   the input file.
#' @param igdata Path to the IgBLAST data directory (containing `database`,
#'   `internal_data`, etc.). This is the `IGDATA` environment variable for IgBLAST.
#' @param organism The organism. One of "human", "mouse", "rabbit", "rat",
#'   "rhesus_monkey".
#' @param loci The receptor loci. One of "ig" or "tr".
#' @param vdb Name of the V gene database. If NULL, a default is constructed based
#'   on organism and loci (e.g., `imgt_human_ig_v`).
#' @param ddb Name of the D gene database.
#' @param jdb Name of the J gene database.
#' @param cdb Name of the C gene database (for IgBLAST >= 1.18.0).
#' @param output_format Output format. Can be "blast" for standard BLAST tabular
#'   format (`-outfmt 7`) or "airr" for the AIRR TSV format (`-outfmt 19`).
#'   "airr" is recommended for easy parsing in R.
#' @param igblast_exec Path to `igblastn` or `igblastp` executable.
#' @param nproc Number of threads to use.
#' @param amino_acid If TRUE, run `igblastp` for amino acid sequences.
#'   Defaults to FALSE, running `igblastn`.
#'
#' @return The path to the output file.
#'
#' @details
#' This function requires NCBI BLAST+ to be installed, with the relevant IgBLAST
#' executable in the system's PATH or its path provided via `igblast_exec`.
#'
#' @examples
#' \dontrun{
#' # Assuming you have downloaded and created databases in "igblast_db"
#' # and have a FASTA file "my_seqs.fasta"
#' runIgBlast(query_file = "my_seqs.fasta",
#'            igdata = "igblast_db",
#'            organism = "human",
#'            loci = "ig",
#'            out_file = "my_seqs.airr.tsv")
#' }
#' @export
runIgBlast <- function(query_file, out_file = NULL, igdata, organism = "human",
                       loci = "ig", vdb = NULL, ddb = NULL, jdb = NULL, cdb = NULL,
                       output_format = "airr", igblast_exec = NULL, nproc = 1,
                       amino_acid = FALSE) {

    if (amino_acid) {
        if(is.null(igblast_exec)) igblast_exec <- "igblastp"
    } else {
        if(is.null(igblast_exec)) igblast_exec <- "igblastn"
    }
    .checkExec(igblast_exec)

    # Convert FASTQ to FASTA if needed
    is_fastq <- any(grepl("^@", readLines(query_file, n = 1)))
    if (is_fastq) {
        message("Converting FASTQ to FASTA")
        fasta_file <- paste0(tools::file_path_sans_ext(query_file), ".fasta")
        fastq_lines <- readLines(query_file)
        fasta_lines <- c()
        for (i in seq(1, length(fastq_lines), by = 4)) {
            fasta_lines <- c(fasta_lines, sub("^@", ">", fastq_lines[i]), fastq_lines[i+1])
        }
        writeLines(fasta_lines, fasta_file)
        query_file <- fasta_file
    }

    if (is.null(out_file)) {
        out_ext <- if (output_format == "airr") "tsv" else "fmt7"
        out_file <- paste0(tools::file_path_sans_ext(query_file), "_igblast.", out_ext)
    }

    db_prefix <- if(amino_acid) "imgt_aa" else "imgt"
    if (is.null(vdb)) vdb <- paste0(db_prefix, "_", organism, "_", loci, "_v")
    if (is.null(ddb) && !amino_acid) ddb <- paste0("imgt_", organism, "_", loci, "_d")
    if (is.null(jdb) && !amino_acid) jdb <- paste0("imgt_", organism, "_", loci, "_j")
    if (is.null(cdb) && !amino_acid) cdb <- paste0("imgt_", organism, "_", loci, "_c")

    args <- c("-igdata", igdata, "-germline_db_V", vdb,
              "-query", query_file, "-out", out_file,
              "-organism", organism, "-ig_seqtype", toupper(loci),
              "-num_threads", nproc)

    if (!amino_acid) {
        args <- c(args, "-germline_db_D", ddb, "-germline_db_J", jdb)
        if (!is.null(cdb)) args <- c(args, "-germline_db_C", cdb)
    }

    if (output_format == "blast") {
        args <- c(args, "-outfmt", "7 std qseq sseq btop")
    } else if (output_format == "airr") {
        args <- c(args, "-outfmt", "19")
    } else {
        stop("Unsupported output_format. Choose 'blast' or 'airr'.")
    }

    # The IGDATA env variable is an alternative to the -igdata argument.
    # Using the argument is more explicit and less prone to side effects.
    message("Running IgBLAST...")
    print(paste(igblast_exec, paste(args, collapse=" ")))

    system2(igblast_exec, args = args)

    message("IgBLAST run complete. Output written to ", out_file)
    return(out_file)
}
