# Argument handling adapted from R's stats::dist() (src/library/stats/R/dist.R,
# R Core Team, GPL >= 2).

#' Fast distance matrices
#'
#' `bdist()` has the same interface and return value as [stats::dist()]: a
#' `"dist"` object with the same attributes, the same per-pair handling of
#' missing and infinite values, and the same rescaling when some
#' coordinates are missing. It is faster because the data are transposed
#' once so each observation is contiguous in memory, pairs are computed in
#' cache-sized tiles, and the work is spread over `threads` threads where
#' the compiler supports OpenMP.
#'
#' For `method = "euclidean"` on data without `Inf` and with at least
#' `getOption("blockqr.dist_gram_min")` columns (default 10, or when running
#' multithreaded with OpenMP 300 on Linux on ARM64 and 1000 elsewhere, from
#' benchmarks on 16-core servers; the direct kernel is as fast or faster
#' below that), inner products come from blocks of a
#' level-3 BLAS matrix product of the column-centered data. With `NA` or
#' `NaN` values, the per-pair sums over the coordinates present in both
#' observations, and their number, come from products with the missingness
#' pattern too, and the result is rescaled exactly as [stats::dist()]
#' does. The shortcut loses accuracy when two observations are much closer
#' to each other than to the column means, so every such pair (squared
#' distance below 1/64 of the sum of the two squared norms) is recomputed
#' directly. Results agree with [stats::dist()] to rounding error; the
#' direct kernel, used otherwise, gives its exact bits. Because the default
#' cutoff depends on the thread count, the same Euclidean call can take the
#' Gram path on one thread and the direct kernel on several, so its last
#' bits can differ between thread counts. For a given path, every thread
#' count gives identical results; fix `blockqr.dist_gram_min` (e.g. `Inf`
#' for exact base R bits) to make them independent of `threads`.
#'
#' `method = "binary"` on data containing `Inf` is passed to
#' [stats::dist()], which warns once per non-finite value.
#'
#' @inheritParams stats::dist
#' @param threads Number of threads for the direct kernels (ignored if the
#'   package was built without OpenMP support). Defaults to
#'   `getOption("blockqr.threads")`, or else the number of physical cores.
#' @param path `"auto"` (default) uses the fast kernels when
#'   `nrow(x)^2 * ncol(x) >= getOption("blockqr.dist_work_min", 1e6)` and
#'   [stats::dist()] otherwise; `"blocked"` and `"base"` force one or the
#'   other. Defaults to `getOption("blockqr.path", "auto")`.
#' @return An object of class `"dist"`, see [stats::dist()]. The `call`
#'   attribute records the call to `bdist()`.
#' @seealso [stats::dist()]
#' @examples
#' x <- matrix(rnorm(500 * 20), 500, 20)
#' all.equal(bdist(x, threads = 2), dist(x), check.attributes = FALSE)
#' all.equal(bdist(x, "manhattan", threads = 2), dist(x, "manhattan"),
#'           check.attributes = FALSE)
#' @export
bdist <- function(x, method = "euclidean", diag = FALSE, upper = FALSE,
                  p = 2, threads = getOption("blockqr.threads"),
                  path = getOption("blockqr.path", "auto"))
{
    path <- .check_path(path)
    threads <- .threads(threads)
    if (!is.na(pmatch(method, "euclidian")))
        method <- "euclidean"
    METHODS <- c("euclidean", "maximum", "manhattan", "canberra", "binary",
                 "minkowski")
    imethod <- pmatch(method, METHODS)
    if (is.na(imethod))
        stop("invalid distance method")
    if (imethod == -1)
        stop("ambiguous distance method")
    x <- as.matrix(x)
    N <- nrow(x)
    use_fast <- switch(path, blocked = TRUE, base = FALSE,
                       as.double(N) * N * ncol(x) >=
                           .opt_num("blockqr.dist_work_min", 1e6))
    if (use_fast && imethod == 5L && is.numeric(x) && any(is.infinite(x)))
        use_fast <- FALSE
    if (!use_fast) {
        .route(path, "bdist", "base R (stats::dist)")
        d <- .with_call(stats::dist(x, method = METHODS[imethod], diag = diag,
                                    upper = upper, p = p), sys.call())
        attr(d, "call") <- match.call()
        return(d)
    }
    gram_min <- .opt_num("blockqr.dist_gram_min", .dist_gram_default(threads))
    gram <- ncol(x) >= gram_min
    .route(path, "bdist", if (imethod == 1L && gram) "blocked kernel (Gram path)"
                          else "blocked kernel (direct)")
    attrs <- if (imethod == 6L)
        list(Size = N, Labels = dimnames(x)[[1L]], Diag = diag,
             Upper = upper, method = METHODS[imethod],
             p = p, call = match.call(), class = "dist")
    else
        list(Size = N, Labels = dimnames(x)[[1L]], Diag = diag,
             Upper = upper, method = METHODS[imethod],
             call = match.call(), class = "dist")
    if (imethod == 1L) .dist_sum_mode()
    d <- .Call(C_bdist, x, imethod, as.double(p), threads, gram)
    attributes(d) <- attrs
    d
}

# Columns from which euclidean distances use the BLAS (Gram) path. Without
# OpenMP threads the direct kernel is as fast or faster below about 10
# columns (Apple M-series, 1,000-8,000 rows: 1.1-2x at 2-8 columns, even
# at 12, Gram path 2-4x ahead from 16-32) and gives base R's exact bits,
# so narrow data stay on it. With 16 threads on 16-core Linux
# servers (inst/bench/gcp/*/dist-paths-16.csv, 5,000-20,000 rows):
# * ARM64: at 10,000 and 20,000 rows the threaded direct kernel is faster
#   below 200-300 columns (up to 4x at 4 columns) and the Gram path from
#   300 (about 2x at 500); at 5,000 rows the Gram path is ahead at most
#   widths, but by a few hundredths of a second.
# * x86: the Gram path is slower than the direct kernel at every width up
#   to 500 columns (1.4-28x), because the BLAS's threads and bdist()'s
#   compete, so it is kept for very wide data only.
.dist_gram_default <- function(threads)
{
    if (threads <= 1L || !.Call(C_has_openmp)) return(10)
    if (grepl("^(aarch64|arm64)", R.version$arch) && R.version$os == "linux-gnu")
        300 else 1000
}

.blockqr_cache <- new.env(parent = emptyenv())

# Does this R's dist() fuse 'dist += dev * dev' into one fma? It depends on
# the compiler R was built with, and euclidean bdist() must round the same
# way to give base R's exact results. Probed once per session on a fixed
# input where the two differ.
.dist_sum_mode <- function()
{
    if (!is.null(.blockqr_cache$dist_mode)) return(.blockqr_cache$dist_mode)
    # a fixed matrix with values like real data (one decimal); the first
    # pair of rows on which fused and unfused sums differ decides
    x <- matrix(round(10 * abs(sin(seq_len(64 * 37) * 0.7))) / 10, 64)
    pr <- .Call(C_dist_probe, x)
    mode <- -1L
    if (!is.null(pr)) {
        base <- as.numeric(stats::dist(x[pr[1:2], , drop = FALSE]))
        mode <- if (base == pr[3L]) 1L else if (base == pr[4L]) 0L else -1L
    }
    .Call(C_dist_set_mode, mode)
    .blockqr_cache$dist_mode <- mode
    mode
}

# Thread count for functions without a 'threads' argument (and the default
# for those with one): getOption("blockqr.threads"), else the physical cores.
.threads <- function(threads = getOption("blockqr.threads"),
                     call = sys.call(-1L))
{
    if (is.null(threads)) return(.default_threads())
    t <- suppressWarnings(as.integer(threads))
    if (length(t) != 1L || is.na(t) || t < 1L || !is.numeric(threads) ||
        t != threads)
        stop(errorCondition(
            "'threads' must be a single positive whole number (see option blockqr.threads)",
            call = call))
    t
}

# Number of physical cores, looked up once per session (detectCores() is
# slow: about 20 ms per call on macOS), capped by OMP_THREAD_LIMIT and, under
# R CMD check --as-cran (_R_CHECK_LIMIT_CORES_), at 2 as CRAN requires.
.default_threads <- function()
{
    n <- .blockqr_cache$threads
    if (is.null(n)) {
        n <- tryCatch(parallel::detectCores(logical = FALSE),
                      error = function(e) NA_integer_)
        n <- if (is.na(n) || n < 1L) 1L else as.integer(n)
        .blockqr_cache$threads <- n
    }
    lim <- suppressWarnings(as.integer(Sys.getenv("OMP_THREAD_LIMIT")))
    if (!is.na(lim) && lim >= 1L) n <- min(n, lim)
    chk <- Sys.getenv("_R_CHECK_LIMIT_CORES_")
    if (nzchar(chk) && !identical(tolower(chk), "false")) n <- min(n, 2L)
    n
}
