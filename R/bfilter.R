# Argument handling adapted from stats::filter() (src/library/stats/R/filter.R,
# R Core Team, GPL >= 2).

#' Fast linear filtering (moving averages and convolutions)
#'
#' `bfilter()` has the same interface and returns the same `"ts"` object as
#' [stats::filter()]. For `method = "convolution"` it computes a block of
#' outputs at once so the inner loop vectorizes, finds windows that contain
#' `NA` or `NaN` with a running count instead of testing every term, and
#' spreads the work over `threads` threads where the compiler supports
#' OpenMP. Each output still sums the filter terms in base R's order, so
#' results agree with [stats::filter()] to rounding error with the same
#' `NA` positions. (A fast Fourier transform would be faster still for long
#' filters but loses accuracy next to large values, so it is not used.)
#'
#' Series containing `Inf` and `method = "recursive"` are passed to
#' [stats::filter()].
#'
#' @inheritParams stats::filter
#' @param threads Number of threads (ignored without OpenMP). Defaults to
#'   `getOption("blockqr.threads")`, or else the number of physical cores.
#' @param path `"auto"` (default) uses the fast kernel when the filter has
#'   at least `getOption("blockqr.filter_min_len", 8)` coefficients and
#'   `NROW(x) * length(filter) >= getOption("blockqr.filter_work_min", 1e5)`,
#'   and [stats::filter()] otherwise; `"blocked"` and `"base"` force one or
#'   the other. Defaults to `getOption("blockqr.path", "auto")`.
#' @return As for [stats::filter()].
#' @seealso [stats::filter()]
#' @examples
#' x <- rnorm(1e5)
#' all.equal(bfilter(x, rep(1 / 101, 101), threads = 2),
#'           stats::filter(x, rep(1 / 101, 101)))
#' @export
bfilter <- function(x, filter, method = c("convolution", "recursive"),
                    sides = 2L, circular = FALSE, init = NULL,
                    threads = getOption("blockqr.threads"),
                    path = getOption("blockqr.path", "auto"))
{
    method <- match.arg(method)
    path <- match.arg(path, c("auto", "blocked", "base"))
    no_init <- missing(init)
    to_base <- function() {
        if (no_init)
            stats::filter(x, filter, method = method, sides = sides,
                          circular = circular)
        else
            stats::filter(x, filter, method = method, sides = sides,
                          circular = circular, init = init)
    }
    if (method == "recursive" || path == "base") return(to_base())
    xo <- x
    x <- as.ts(x)
    storage.mode(x) <- "double"
    xtsp <- tsp(x)
    n <- as.integer(NROW(x))
    if (is.na(n)) stop(gettextf("invalid value of %s", "NROW(x)"), domain = NA)
    nser <- NCOL(x)
    filter <- as.double(filter)
    nfilt <- as.integer(length(filter))
    if (is.na(nfilt)) stop(gettextf("invalid value of %s", "length(filter)"),
                           domain = NA)
    if (anyNA(filter)) stop("missing values in 'filter'")
    if (nfilt > n) stop("'filter' is longer than time series")
    sides <- as.integer(sides)
    if (is.na(sides) || (sides != 1L && sides != 2L))
        stop("argument 'sides' must be 1 or 2")
    circular <- as.logical(circular)
    if (is.na(circular)) stop("'circular' must be logical and not NA")
    if (any(is.infinite(x)) || any(is.infinite(filter)) ||
        (path == "auto" &&
         (nfilt < getOption("blockqr.filter_min_len", 8) ||
          as.double(n) * nfilt < getOption("blockqr.filter_work_min", 1e5)))) {
        x <- xo
        return(to_base())
    }
    if (is.null(threads)) threads <- .default_threads()
    threads <- as.integer(threads)
    if (length(threads) != 1L || is.na(threads) || threads < 1L)
        stop("'threads' must be a single positive whole number")
    if (is.matrix(x)) {
        y <- matrix(NA, n, nser)
        for (i in seq_len(nser))
            y[, i] <- .Call(C_bfilter, as.double(x[, i]), filter, sides,
                            circular, threads)
    } else
        y <- .Call(C_bfilter, as.double(x), filter, sides, circular, threads)
    tsp(y) <- xtsp
    class(y) <- if (nser > 1L) c("mts", "ts") else "ts"
    y
}
