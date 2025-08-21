library(dplyr)
library(purrr)

# AutoVivification function equivalent in R
AutoVivification <- function() {
  structure(list(), class = "AutoVivification")
}

# Accessor function to mimic __getitem__
#' @exportS3Method "[" AutoVivification
`[.AutoVivification` <- function(x, i) {
  if (!exists(i, envir = x, inherits = FALSE)) {
    x[[i]] <- AutoVivification()
  }
  x[[i]]
}


append_auto <- function(x, item) {
  largest_key <- if (length(names(x)) > 0) max(as.numeric(names(x)), na.rm = TRUE) else -1
  if (is.na(largest_key)) largest_key <- 0 else largest_key <- largest_key + 1
  x[[as.character(largest_key)]] <- item
  x
}


count_auto <- function(x, item) {
  sum(unlist(x) == item)
}


