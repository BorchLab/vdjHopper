#' @title Read IgBLAST results in AIRR format
#' @description Reads the output of IgBLAST when run with `-outfmt 19` (AIRR format).
#'
#' @param file The path to the IgBLAST output file.
#'
#' @return A data.frame containing the parsed IgBLAST results.
#'
#' @importFrom utils read.delim
#' @import lattice
#' @import latticeExtra
#'
#' @export
readIgBlast <- function(file) {
    # IgBLAST output with -outfmt 19 is a tab-separated file.
    # The first line is the header.
    # We can use read.delim to read it directly.
    # We use check.names=TRUE to ensure that the column names are valid R identifiers.
    df <- utils::read.delim(file, header = TRUE, sep = "\t", check.names = TRUE)
    return(df)
}
