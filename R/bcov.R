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
#' product per pair of columns, while these functions center the data once
#' (with base R's two-pass mean) and form all cross products with a single
#' level-3 BLAS call (`dsyrk` / `dgemm`), which is much faster for many
#' columns and benefits from a multithreaded BLAS.
#'
#' Results agree with base R to rounding error (relative differences
#' typically of order `1e-14`), not bit for bit, because BLAS accumulates in double
#' rather than long double precision. Column means, variances and the
#' scales of correlations use compensated (Neumaier) summation in double
#' precision, which is at least as accurate as base R's long double and,
#' unlike long double, runs at full speed on every platform.
#'
#' For `use = "pairwise.complete.obs"`, all pairwise sums are built from a
#' few matrix products of the zero-filled data and its missingness pattern,
#' after shifting every column by its mean. Any pair for which that
#' one-pass formula would lose more than about three digits is recomputed
#' with base R's exact two-pass loop. Pairs within that limit keep the
#' one-pass result, so on badly scaled data (for example columns sharing a
#' large offset such as `1e8`, with missingness that differs between
#' pairs) the difference from base R can be larger than usual: up to about
#' `1e-11` has been measured.
#'
#' Spearman correlations rank the data as base R does and then use the fast
#' Pearson kernel. With `use = "pairwise.complete.obs"`, base R re-ranks the
#' rows shared by every pair of columns in an R loop; `bcor()` sorts each
#' column once and reads off each pair's ranks in a single pass, in C and
#' in parallel. (Inputs with no rows or a single column take base R's own
#' path, whose `diag(diag(r))` step can fail for one column.)
#'
#' Kendall correlations use Knight's `O(n log n)` algorithm (sorting and
#' counting inversions) instead of base R's comparison of every pair of
#' observations, which is `O(n^2)` per pair of columns. The counts are exact
#' integers and the final arithmetic follows base R, so results are
#' identical to [stats::cor()], including every `use =` option and the
#' per-pair warnings of `use = "pairwise.complete.obs"`. Pairs of columns
#' are spread over `threads` threads where the package was built with
#' OpenMP; results do not depend on the number of threads. One
#' difference: with `use = "everything"`, no `y` and a column containing
#' `NA`, base R reads an uninitialized value and may warn "the standard
#' deviation is zero" at random; `bcor()` does not.
#'
#' @inheritParams stats::cor
#' @param path `"auto"` (default) uses the fast kernels when base R's work
#'   is at least `getOption("blockqr.cov_work_min", 1e5)`, and the `stats`
#'   function otherwise. The work is `nrow(x) * ncol(x) * ncol(y)`, with
#'   `nrow(x)` squared for Kendall (base R compares every pair of
#'   observations) and multiplied by 100 for pairwise Spearman (base R
#'   loops over pairs of columns in R). `"blocked"` always uses the fast
#'   kernels and `"base"` always the `stats` function. Defaults to
#'   `getOption("blockqr.path", "auto")`.
#' @param threads Number of threads for the Kendall and Spearman kernels
#'   (ignored if the package was built without OpenMP support; the Pearson
#'   kernel uses the BLAS's own threads). Defaults to
#'   `getOption("blockqr.threads")`, or else the number of physical cores.
#'   `bvar()` has no such argument, since it only computes Pearson
#'   (co)variances.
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
                 threads = getOption("blockqr.threads"),
                 path = getOption("blockqr.path", "auto"))
{
    path <- .check_path(path)
    threads <- .threads(threads)
    .with_call(.bcorcov(x, y, use, method, path, cor = TRUE, threads),
               sys.call())
}

#' @rdname bcor
#' @export
bcov <- function(x, y = NULL, use = "everything",
                 method = c("pearson", "kendall", "spearman"),
                 threads = getOption("blockqr.threads"),
                 path = getOption("blockqr.path", "auto"))
{
    path <- .check_path(path)
    threads <- .threads(threads)
    .with_call(.bcorcov(x, y, use, method, path, cor = FALSE, threads),
               sys.call())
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
    path <- .check_path(path)
    if (is.data.frame(x)) x <- as.matrix(x) else if (!is.null(x)) stopifnot(is.atomic(x))
    if (is.data.frame(y)) y <- as.matrix(y) else if (!is.null(y)) stopifnot(is.atomic(y))
    if (!.bcov_use_blas(x, y, path)) {
        .route(path, "bvar", "base R (stats::var)")
        return(stats::var(x, y, use = use))
    }
    .route(path, "bvar", "blocked kernel (BLAS cross products)")
    .Call(C_bcov, x, y, na.method, FALSE, FALSE, 1L)
}

# Report errors and warnings raised in the helpers (or in the stats
# function they fall back to) against the user's call, as base R does.
.with_call <- function(expr, call)
{
    withCallingHandlers(expr,
        error = function(e) {
            e$call <- call
            stop(e)
        },
        warning = function(w) {
            w$call <- call
            warning(w)
            invokeRestart("muffleWarning")
        })
}

.bcov_use_blas <- function(x, y, path, method = "pearson", pairwise = FALSE)
{
    if (path == "blocked") return(TRUE)
    if (path == "base") return(FALSE)
    n <- as.double(NROW(x))
    px <- if (is.matrix(x)) ncol(x) else 1
    py <- if (is.null(y)) px else if (is.matrix(y)) ncol(y) else 1
    # base R's cost per pair of columns: n for Pearson, n^2 for Kendall,
    # an R-level loop iteration plus two sorts for pairwise Spearman
    work <- if (method == "kendall") n * n
            else if (method == "spearman" && pairwise) 100 * n
            else n
    work * px * py >= .opt_num("blockqr.cov_work_min", 1e5)
}

.bcorcov <- function(x, y, use, method, path, cor, threads)
{
    who <- if (cor) "bcor" else "bcov"
    na.method <- pmatch(use, c("all.obs", "complete.obs",
                               "pairwise.complete.obs", "everything",
                               "na.or.complete"))
    if (is.na(na.method)) stop("invalid 'use' argument")
    method <- match.arg(method, c("pearson", "kendall", "spearman"))
    fallback <- function() {
        .route(path, who, paste0("base R (stats::", if (cor) "cor" else "cov", ")"))
        f <- if (cor) stats::cor else stats::cov
        f(x, y, use = use, method = method)
    }
    if (na.method == 3L && method != "pearson" &&
        (!cor || (is.null(y) && is.matrix(x) && (nrow(x) == 0L || ncol(x) == 1L))))
        # base rejects cov(use = "pairwise") for ranks; with no rows it
        # returns NA, and with one column its diag(diag(r)) step can fail:
        # leave those cheap corner cases to stats for identical behavior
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
    if (!.bcov_use_blas(x, y, path, method, na.method == 3L))
        return(fallback())

    # base R's Rank(): apply(u, 2, rank, na.last = "keep"), with the
    # column ranking done in C (same average ranks, one sort per column)
    Rank <- function(u) {
        if (length(u) == 0L) u
        else if (is.matrix(u)) {
            if (nrow(u) > 1L) {
                r <- .Call(C_colrank, u, threads)
                dimnames(r) <- dimnames(u)
                r
            } else row(u)
        } else rank(u, na.last = "keep")
    }
    .route(path, who, paste0("blocked kernel (", switch(method,
        pearson = "BLAS cross products", kendall = "Kendall",
        spearman = "Spearman"), ")"))
    if (method == "pearson")
        return(.Call(C_bcov, x, y, na.method, cor, FALSE, 1L))
    if (method == "spearman" && na.method == 3L) {
        # base re-ranks the complete rows of every pair; done in C
        if (!is.null(y) && (length(x) == 0L || length(y) == 0L))
            stop("both 'x' and 'y' must be non-empty")
        return(.Call(C_bcov, x, y, na.method, cor, 2L, threads))
    }
    if (method == "kendall") {
        # Kendall only depends on order, so base R's ranking is not needed
        if (na.method == 3L && !is.null(y) && (length(x) == 0L || length(y) == 0L))
            stop("both 'x' and 'y' must be non-empty")
        if (na.method %in% c(1L, 4L)) {
            # base R ranks first, and its Rank() turns a one-row matrix
            # into row(x), which drops any NA in that row
            if (is.matrix(x) && nrow(x) == 1L) x <- row(x)
            if (is.matrix(y) && nrow(y) == 1L) y <- row(y)
        } else if (na.method %in% c(2L, 5L)) {
            # here base ranks the complete rows; when exactly one is left,
            # the same row() turns it into a matrix without dimnames
            ok <- if (is.null(y)) stats::complete.cases(x) else stats::complete.cases(x, y)
            if (sum(ok) == 1L) {
                if (is.matrix(x)) x <- row(x[ok, , drop = FALSE])
                if (is.matrix(y)) y <- row(y[ok, , drop = FALSE])
            }
        }
        return(.Call(C_bcov, x, y, na.method, cor, 1L, threads))
    }
    # spearman, na.method != 3
    if (na.method %in% c(2L, 5L)) {
        if (is.null(y)) {
            .Call(C_bcov, Rank(na.omit(x)), NULL, na.method, cor, FALSE, 1L)
        } else {
            nas <- attr(na.omit(cbind(x, y)), "na.action")
            dropNA <- function(x, nas) {
                if (length(nas)) {
                    if (is.matrix(x)) x[-nas, , drop = FALSE] else x[-nas]
                } else x
            }
            .Call(C_bcov, Rank(dropNA(x, nas)), Rank(dropNA(y, nas)),
                  na.method, cor, FALSE, 1L)
        }
    } else {
        x <- Rank(x)
        if (!is.null(y)) y <- Rank(y)
        .Call(C_bcov, x, y, na.method, cor, FALSE, 1L)
    }
}
