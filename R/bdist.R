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
#' For `method = "euclidean"` on data without `NA`, `NaN` or `Inf` and with
#' at least `getOption("blockqr.dist_gram_min")` columns (default 64 when
#' running multithreaded with OpenMP, else 2), inner products
#' come from blocks of a level-3 BLAS matrix product of the column-centred
#' data. That shortcut loses accuracy when two observations are much closer
#' to each other than to the column means, so every such pair (squared
#' distance below 1/64 of the sum of the two squared norms) is recomputed
#' directly. Results agree with [stats::dist()] to rounding error.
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
    path <- match.arg(path, c("auto", "blocked", "base"))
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
                           getOption("blockqr.dist_work_min", 1e6))
    if (use_fast && imethod == 5L && is.numeric(x) && any(is.infinite(x)))
        use_fast <- FALSE
    if (!use_fast) {
        d <- stats::dist(x, method = METHODS[imethod], diag = diag,
                         upper = upper, p = p)
        attr(d, "call") <- match.call()
        return(d)
    }
    if (is.null(threads)) threads <- .default_threads()
    threads <- as.integer(threads)
    if (length(threads) != 1L || is.na(threads) || threads < 1L)
        stop("'threads' must be a single positive whole number")
    gram_min <- getOption("blockqr.dist_gram_min",
                          if (threads > 1L && .Call(C_has_openmp)) 64 else 2)
    gram <- ncol(x) >= gram_min
    attrs <- if (imethod == 6L)
        list(Size = N, Labels = dimnames(x)[[1L]], Diag = diag,
             Upper = upper, method = METHODS[imethod],
             p = p, call = match.call(), class = "dist")
    else
        list(Size = N, Labels = dimnames(x)[[1L]], Diag = diag,
             Upper = upper, method = METHODS[imethod],
             call = match.call(), class = "dist")
    d <- .Call(C_bdist, x, imethod, as.double(p), threads, gram)
    attributes(d) <- attrs
    d
}

.default_threads <- function()
{
    n <- tryCatch(parallel::detectCores(logical = FALSE),
                  error = function(e) NA_integer_)
    if (is.na(n) || n < 1L) 1L else as.integer(n)
}
