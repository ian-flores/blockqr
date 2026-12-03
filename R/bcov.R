# Covariance and correlation on level-3 BLAS. The argument handling below is
# adapted from R's stats::cor() / cov() / var() (src/library/stats/R/cor.R,
# R Core Team, GPL >= 2) so that results, errors and warnings match; only
# the Pearson kernel is replaced.

#' Fast covariance and correlation
#'
#' `bcor()`, `bcov()` and `bvar()` have the same interface and return values
#' as [stats::cor()], [stats::cov()] and [stats::var()], including every
#' `use =` option, missing-value handling, dimnames, the clamping of
#' correlations to \[-1, 1\] and the "standard deviation is zero" warning.
#' The difference is the Pearson kernel: base R computes one long-double dot
#' product per pair of columns, while these functions centre the data once
#' (with base R's two-pass mean) and form all cross products with a single
#' level-3 BLAS call (`dsyrk` / `dgemm`), which is much faster for many
#' columns and benefits from a multithreaded BLAS.
#'
#' Results agree with base R to rounding error (relative differences of
#' order `1e-14`), not bit for bit, because BLAS accumulates in double
#' rather than long double precision. Column means, variances and the
#' scales of correlations are still accumulated in long double.
#'
#' For `use = "pairwise.complete.obs"`, all pairwise sums are built from a
#' few matrix products of the zero-filled data and its missingness pattern,
#' after shifting every column by its mean. Any pair for which that
#' one-pass formula would lose more than about three digits is recomputed
#' with base R's exact two-pass loop.
#'
#' Spearman correlations rank the data as base R does and then use the fast
#' Pearson kernel, except with `use = "pairwise.complete.obs"`, where base R
#' re-ranks every pair separately; that case and all Kendall correlations
#' are passed to the `stats` functions unchanged.
#'
#' @inheritParams stats::cor
#' @param path `"auto"` (default) uses the BLAS kernel when the work
#'   `nrow(x) * ncol(x) * ncol(y)` is at least
#'   `getOption("blockqr.cov_work_min", 1e5)` and the `stats` function
#'   otherwise; `"blocked"` always uses the BLAS kernel and `"base"` always
#'   the `stats` function. Defaults to `getOption("blockqr.path", "auto")`.
#' @return As for [stats::cor()], [stats::cov()] and [stats::var()].
#' @seealso [stats::cor()]
#' @examples
#' x <- matrix(rnorm(2000), 200, 10)
#' all.equal(bcor(x), cor(x))
#' x[sample(length(x), 50)] <- NA
#' all.equal(bcor(x, use = "pairwise.complete.obs"),
#'           cor(x, use = "pairwise.complete.obs"))
#' @export
bcor <- function(x, y = NULL, use = "everything",
                 method = c("pearson", "kendall", "spearman"),
                 path = getOption("blockqr.path", "auto"))
{
    .bcorcov(x, y, use, method, path, cor = TRUE)
}

#' @rdname bcor
#' @export
bcov <- function(x, y = NULL, use = "everything",
                 method = c("pearson", "kendall", "spearman"),
                 path = getOption("blockqr.path", "auto"))
{
    .bcorcov(x, y, use, method, path, cor = FALSE)
}

#' @rdname bcor
#' @inheritParams stats::var
#' @export
bvar <- function(x, y = NULL, na.rm = FALSE, use,
                 path = getOption("blockqr.path", "auto"))
{
    if (missing(use))
        use <- if (na.rm) "na.or.complete" else "everything"
    na.method <- pmatch(use, c("all.obs", "complete.obs",
                               "pairwise.complete.obs", "everything",
                               "na.or.complete"))
    if (is.na(na.method)) stop("invalid 'use' argument")
    path <- match.arg(path, c("auto", "blocked", "base"))
    if (is.data.frame(x)) x <- as.matrix(x) else if (!is.null(x)) stopifnot(is.atomic(x))
    if (is.data.frame(y)) y <- as.matrix(y) else if (!is.null(y)) stopifnot(is.atomic(y))
    if (!.bcov_use_blas(x, y, path))
        return(stats::var(x, y, use = use))
    .Call(C_bcov, x, y, na.method, FALSE)
}

.bcov_use_blas <- function(x, y, path)
{
    if (path == "blocked") return(TRUE)
    if (path == "base") return(FALSE)
    n <- NROW(x)
    px <- if (is.matrix(x)) ncol(x) else 1
    py <- if (is.null(y)) px else if (is.matrix(y)) ncol(y) else 1
    as.double(n) * px * py >= getOption("blockqr.cov_work_min", 1e5)
}

.bcorcov <- function(x, y, use, method, path, cor)
{
    na.method <- pmatch(use, c("all.obs", "complete.obs",
                               "pairwise.complete.obs", "everything",
                               "na.or.complete"))
    if (is.na(na.method)) stop("invalid 'use' argument")
    method <- match.arg(method, c("pearson", "kendall", "spearman"))
    path <- match.arg(path, c("auto", "blocked", "base"))
    fallback <- function() {
        f <- if (cor) stats::cor else stats::cov
        f(x, y, use = use, method = method)
    }
    if (method == "kendall" ||
        (method == "spearman" && na.method == 3L))
        return(fallback())
    if (is.data.frame(y)) y <- as.matrix(y)
    if (is.data.frame(x)) x <- as.matrix(x)
    if (!is.matrix(x) && is.null(y))
        stop("supply both 'x' and 'y' or a matrix-like 'x'")
    if (cor) {
        if (!(is.numeric(x) || is.logical(x))) stop("'x' must be numeric")
        stopifnot(is.atomic(x))
        if (!is.null(y)) {
            if (!(is.numeric(y) || is.logical(y))) stop("'y' must be numeric")
            stopifnot(is.atomic(y))
        }
    } else {
        stopifnot(is.numeric(x) || is.logical(x), is.atomic(x))
        if (!is.null(y)) stopifnot(is.numeric(y) || is.logical(y), is.atomic(y))
    }
    if (!.bcov_use_blas(x, y, path))
        return(fallback())

    Rank <- function(u) {
        if (length(u) == 0L) u
        else if (is.matrix(u)) {
            if (nrow(u) > 1L) apply(u, 2L, rank, na.last = "keep") else row(u)
        } else rank(u, na.last = "keep")
    }
    if (method == "pearson")
        return(.Call(C_bcov, x, y, na.method, cor))
    # spearman, na.method != 3
    if (na.method %in% c(2L, 5L)) {
        if (is.null(y)) {
            .Call(C_bcov, Rank(na.omit(x)), NULL, na.method, cor)
        } else {
            nas <- attr(na.omit(cbind(x, y)), "na.action")
            dropNA <- function(x, nas) {
                if (length(nas)) {
                    if (is.matrix(x)) x[-nas, , drop = FALSE] else x[-nas]
                } else x
            }
            .Call(C_bcov, Rank(dropNA(x, nas)), Rank(dropNA(y, nas)),
                  na.method, cor)
        }
    } else {
        x <- Rank(x)
        if (!is.null(y)) y <- Rank(y)
        .Call(C_bcov, x, y, na.method, cor)
    }
}
