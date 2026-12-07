# Swap blockqr's functions in for the base R functions they replace, in
# the base and stats namespaces, so that any code (R's own regression
# tests, other packages' test suites) runs through blockqr unchanged.
#
#   source("validation/shim.R"); blockqr_shim()
#
# The swap itself is the package's: blockqr_enable() (R/enable.R), which
# says what a replacement does and does not do. This file adds only what
# validation needs on top:
#
# - options(blockqr.path = "blocked"), so blockqr uses its own kernels
#   even for small inputs, where it would normally hand them to base R;
# - blockqr_shim_log(), which counts how often each replacement ran;
# - compare mode, options(blockqr_shim.compare = TRUE): each replacement
#   also runs base R on the same argument values and records the calls
#   whose results differ (blockqr_shim_mismatches()).

.shim <- new.env()
.shim$calls <- list()
.shim$mismatch <- list()

blockqr_shim <- function(path = "blocked")
{
    suppressPackageStartupMessages(library(blockqr))
    options(blockqr.path = path)
    keys <- blockqr_enable(quiet = TRUE)
    for (key in keys)
        if (is.null(.shim$calls[[key]])) .shim$calls[[key]] <- 0L
    swap <- get(".swap", envir = asNamespace("blockqr"))
    swap$on_call <- shim_count
    swap$on_value <- shim_compare
    invisible(keys)
}

shim_count <- function(key)
    .shim$calls[[key]] <- .shim$calls[[key]] + 1L

# Compare mode: run base R too and record a call whose value differs.
shim_compare <- function(key, call, value, base)
{
    if (!isTRUE(getOption("blockqr_shim.compare"))) return(invisible())
    ov <- tryCatch(suppressWarnings(base()), error = function(err) err)
    num <- function(z) if (inherits(z, "qr")) c(z$rank, z$pivot) else
        if (is.list(z)) unlist(unclass(z)[intersect(names(z),
        c("coefficients", "residuals", "acf", "fitted.values"))]) else as.vector(z)
    d <- tryCatch({
        a <- num(ov); b <- num(value)
        if (!is.numeric(a) || length(a) != length(b)) NA_real_
        else max(abs(a - b) / pmax(abs(a), 1e-300), na.rm = TRUE)
    }, error = function(err) NA_real_, warning = function(w) NA_real_)
    if (is.na(d) || d > getOption("blockqr_shim.tol", 1e-10))
        .shim$mismatch[[length(.shim$mismatch) + 1L]] <- list(
            fun = key, call = paste(deparse(call), collapse = " "), maxrel = d,
            dims = "")
    invisible()
}

blockqr_shim_log <- function()
    unlist(.shim$calls)

# With options(blockqr_shim.compare = TRUE), the calls whose results
# differed from base R's by more than getOption("blockqr_shim.tol", 1e-10)
# (relative, elementwise).
blockqr_shim_mismatches <- function()
    do.call(rbind, lapply(.shim$mismatch, as.data.frame))
