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
#' @param sides for convolution filters only. If `sides = 1` the filter
#'   coefficients are for past values only; if `sides = 2` they are
#'   centered around lag 0. In that case the length of the filter should be
#'   odd, but if it is even, more of the filter is forward in time than
#'   backward. As in [stats::filter()].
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
    path <- .check_path(path)
    threads <- .threads(threads)
    no_init <- missing(init)
    call <- sys.call()
    to_base <- function() {
        .route(path, "bfilter", "base R (stats::filter)")
        .with_call(if (no_init)
            stats::filter(x, filter, method = method, sides = sides,
                          circular = circular)
        else
            stats::filter(x, filter, method = method, sides = sides,
                          circular = circular, init = init), call)
    }
    if (method == "recursive" || path == "base") return(to_base())
    # Decide the auto hand-off before copying the input.
    if (path == "auto" &&
        (length(filter) < .opt_num("blockqr.filter_min_len", 8) ||
         as.double(NROW(x)) * length(filter) <
             .opt_num("blockqr.filter_work_min", 1e5)))
        return(to_base())
    .filter_sum_mode()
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
         (nfilt < .opt_num("blockqr.filter_min_len", 8) ||
          as.double(n) * nfilt < .opt_num("blockqr.filter_work_min", 1e5)))) {
        x <- xo
        return(to_base())
    }
    .route(path, "bfilter", "blocked kernel")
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

# Does this R's filter() fuse 'z += filter[j] * tmp' into one fma? It
# depends on how R was built, and bfilter() must round the same way to give
# base R's exact bits. Probed once per session, on a fixed input, at the
# first output where the two differ.
.filter_sum_mode <- function()
{
    if (!is.null(.blockqr_cache$filter_mode)) return(.blockqr_cache$filter_mode)
    x <- round(100 * sin(seq_len(4000) * 0.37), 3)
    f <- c(0.3, 1 / 3, 0.7, 0.123)
    pr <- .Call(C_filter_probe, x, f)
    mode <- -1L
    if (!is.null(pr)) {
        i <- as.integer(pr[1L])
        base <- stats::filter(x[(i - 3L):i], f, sides = 1L)[4L]
        mode <- if (base == pr[2L]) 1L else if (base == pr[3L]) 0L else -1L
    }
    .Call(C_filter_set_mode, mode)
    .blockqr_cache$filter_mode <- mode
    mode
}
