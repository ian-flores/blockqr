#' Blocked QR decomposition with dqrdc2 (LINPACK) semantics
#'
#' `bqr()` computes the same decomposition as `qr(x, tol, LAPACK = FALSE)`
#' (R's `dqrdc2`: Householder QR with *limited* column pivoting) with a
#' blocked, level-3 BLAS algorithm. The result has class `"qr"` with the
#' same components and storage format (`qr`, `rank`, `qraux`, `pivot`), so
#' base functions such as [qr.coef()], [qr.qty()], [qr.Q()], [qr.R()],
#' [qr.resid()] and [qr.fitted()] work on it unchanged.
#'
#' Rank and pivot are identical to `base::qr()`; `qr[, 1:rank]` and
#' `qraux[1:rank]` agree to rounding error. Columns beyond the rank hold
#' cancellation noise in both algorithms and are not comparable.
#'
#' For small problems blocking does not pay off, and with `path = "auto"`
#' the call is forwarded to `base::qr(x, tol, LAPACK = FALSE)`; see
#' [bqr_use_blocked()] for the rule. With `LAPACK = TRUE` the call always
#' goes to `base::qr(x, tol = tol, LAPACK = TRUE, ...)` (LAPACK's
#' `dgeqp3`, which pivots differently and has no blocked counterpart here).
#'
#' @param x a numeric matrix (or an object coercible by [as.matrix()]).
#'   Non-finite values are an error, as in `qr()`.
#' @param tol tolerance for detecting linear dependencies, as in [qr()].
#' @param LAPACK logical, as in [qr()]: if `TRUE`, use LAPACK via
#'   `base::qr()` (see Details).
#' @param ... further arguments passed to `base::qr()` when the call is
#'   forwarded to it, and otherwise ignored, as in [qr()].
#' @param nb block (panel) size of the blocked algorithm. Defaults to
#'   `getOption("blockqr.nb", 32)`.
#' @param path `"auto"` (blocked only for large enough problems),
#'   `"blocked"` (always use the blocked code) or `"base"` (always use
#'   `base::qr()`). The default can be set with
#'   `options(blockqr.path = ...)`.
#' @param panel `"level2"` (default) applies pending reflectors within a
#'   panel with `dgemv`; `"level1"` uses `dqrdc2`-style `ddot`/`daxpy`
#'   (for experiments).
#' @return A list of class `"qr"`, laid out exactly as the value of
#'   `qr(x, LAPACK = FALSE)`.
#' @seealso [qr()], [bqr_lm.fit()], [blm()]
#' @examples
#' set.seed(1)
#' x <- matrix(rnorm(200 * 20), 200, 20)
#' x[, 5] <- x[, 1] + x[, 2]          # aliased column
#' q <- bqr(x, path = "blocked")
#' q$rank
#' identical(q$pivot, qr(x)$pivot)
#' y <- rnorm(200)
#' all.equal(qr.coef(q, y), qr.coef(qr(x), y))
#' @export
bqr <- function(x, tol = 1e-07, LAPACK = FALSE, ...,
                nb = getOption("blockqr.nb", 32L),
                path = getOption("blockqr.path", "auto"),
                panel = c("level2", "level1"))
{
    path <- .check_path(path)
    panel <- match.arg(panel)
    if (!isFALSE(LAPACK)) {
        .route(path, "bqr", "base R (qr, LAPACK)")
        return(base::qr(x, tol = tol, LAPACK = LAPACK, ...))
    }
    tol <- .check_tol(tol)
    nb <- .check_nb(nb)
    x <- as.matrix(x)
    # complex input always goes to base R, whatever its size
    if (is.complex(x) || path == "base" ||
        (path == "auto" && !bqr_use_blocked(nrow(x), ncol(x)))) {
        .route(path, "bqr", "base R (qr)")
        return(base::qr(x, tol = tol, LAPACK = FALSE, ...))
    }
    .route(path, "bqr", "blocked QR")
    p <- as.integer(ncol(x))
    if (is.na(p)) stop("invalid ncol(x)")
    n <- as.integer(nrow(x))
    if (is.na(n)) stop("invalid nrow(x)")
    if (1.0 * n * p > 2147483647) stop("too large a matrix for LINPACK")
    storage.mode(x) <- "double"
    res <- .Call(C_bqr, x, as.double(tol), as.integer(nb), panel == "level1")
    if (!is.null(cn <- colnames(x)))
        colnames(res$qr) <- cn[res$pivot]
    class(res) <- "qr"
    res
}

#' Decide whether the blocked algorithm is used
#'
#' With `path = "auto"`, [bqr()], [bqr_lm.fit()], [blm()] and
#' [bqr_glm.fit()] use the blocked algorithm only when
#' `p >= p_min` and `n >= p_min` (default 64), `n * p^2 >= work_min`
#' (default 2e8), and
#' either `n / p <= tall_max` or `p >= tall_p_min` (default 300);
#' otherwise they forward to the unblocked base R code (`qr()`,
#' `.lm.fit()`), which is as fast or faster there. They also forward
#' everything when `fast_blas` is `FALSE`.
#'
#' The blocked algorithm does most of its work in level-3 BLAS calls, so it
#' needs an optimized BLAS. With R's reference BLAS (the default on Windows
#' and in CRAN's macOS build, and Debian/Ubuntu's `libblas3`) those calls
#' are plain loops, and in the package benchmarks the blocked QR was
#' 0.6-0.9x the speed of base R and the least-squares fit 0.4-0.8x, at
#' every size tried. `fast_blas` defaults to `FALSE` when the loaded BLAS
#' looks like the reference one: R's `Rblas` or a netlib `libblas` that
#' reports no threads, and on Windows any BLAS, since there it cannot be
#' identified. If you replaced `Rblas.dll` with an optimized build, set
#' `options(blockqr.fast_blas = TRUE)`. [bcor()], [bdist()] and the other
#' functions do not depend on this and stay fast with the reference BLAS.
#' An R built with its internal BLAS linked into `libR` (configure option
#' `--disable-BLAS-shlib`), which reports `libR` as the BLAS, is treated
#' as reference too. A known limitation: FlexiBLAS is always treated as
#' optimized, even when its `NETLIB` backend is selected; in that case set
#' `options(blockqr.fast_blas = FALSE)`.
#'
#' The `tall_max` condition matters most on Linux with a multithreaded
#' BLAS. There the BLAS speeds up base R's column-at-a-time code, while the
#' blocked algorithm's many small BLAS calls gain little from threads, so on
#' very tall, moderately wide matrices the two are even. On 16-core Linux
#' servers with OpenBLAS the blocked least-squares fit was 1.02-1.3x
#' faster up to `n / p = 300`, about even at 400 and up to 1.7x *slower*
#' above that with fewer than 300 columns (0.90x at 100,000 x 200), while
#' from 300 columns it was faster at every height measured (1.2-3.8x, up
#' to `n / p = 3,333`). The default `tall_max` is therefore 300 on Linux
#' when the BLAS reports more than one thread (detected for OpenBLAS,
#' FlexiBLAS, MKL and BLIS). The BLAS thread count is read on every call,
#' so changing it at run time (e.g. with
#' `RhpcBLASctl::blas_set_num_threads()`) takes effect.
#'
#' On macOS the default `tall_max` is 10,000, with any number of BLAS
#' threads. On an Apple M1 Pro with OpenBLAS, 100-column QR, least-squares
#' and logistic fits were 1.1-1.3x faster blocked at `n / p = 10,000`
#' (1,000,000 rows), but at 20,000 the logistic fit was 0.8x; with 64
#' columns the blocked code was 0.4-1.0x at `n / p` of 15,625 and above
#' (`inst/bench/tall-grid-mac-1.csv` and `tall-grid-mac-all.csv`). No
#' matrix with 200 to 299 columns was timed above `n / p = 5,000`.
#' Elsewhere (Windows, Linux with one BLAS thread or an unknown count)
#' the default is `Inf`.
#'
#' The defaults come from the package benchmarks
#' (`system.file("bench", "RESULTS.md", package = "blockqr")`) and can be
#' changed with `options(blockqr.p_min = , blockqr.work_min = ,
#' blockqr.tall_max = , blockqr.tall_p_min = , blockqr.fast_blas = )`.
#'
#' @param n,p number of rows and columns.
#' @param p_min,work_min,tall_max,tall_p_min thresholds, see Details.
#' @param fast_blas `TRUE` if the BLAS is an optimized one; see Details.
#' @return `TRUE` or `FALSE`.
#' @examples
#' bqr_use_blocked(100, 5, fast_blas = TRUE)                    # small: base R
#' bqr_use_blocked(1e4, 200, fast_blas = TRUE)                  # blocked
#' bqr_use_blocked(1e6, 200, tall_max = 300, fast_blas = TRUE)  # very tall: base R
#' bqr_use_blocked(1e6, 500, tall_max = 300, fast_blas = TRUE)  # wide enough: blocked
#' bqr_use_blocked(1e4, 200, fast_blas = FALSE)                 # reference BLAS: base R
#' @export
bqr_use_blocked <- function(n, p,
                            p_min = getOption("blockqr.p_min", 64),
                            work_min = getOption("blockqr.work_min", 2e8),
                            tall_max = getOption("blockqr.tall_max",
                                                 .tall_max_default()),
                            tall_p_min = getOption("blockqr.tall_p_min", 300),
                            fast_blas = getOption("blockqr.fast_blas",
                                                  !.blas_is_reference()))
{
    one <- function(v) is.numeric(v) && length(v) == 1L && !is.na(v)
    if (!one(p_min) || !one(work_min))
        stop("'blockqr.p_min' and 'blockqr.work_min' must be single numbers")
    if (!one(tall_max) || !one(tall_p_min))
        stop("'blockqr.tall_max' and 'blockqr.tall_p_min' must be single numbers")
    if (!is.logical(fast_blas) || length(fast_blas) != 1L || is.na(fast_blas))
        stop("'blockqr.fast_blas' must be TRUE or FALSE")
    fast_blas && p >= p_min && n >= p_min && (as.double(n) * p * p) >= work_min &&
        (p >= tall_p_min || as.double(n) <= tall_max * p)
}

# Default for bqr_use_blocked()'s tall_max: 300 on Linux with a
# multithreaded BLAS (inst/bench/RESULTS.md), 10,000 on macOS
# (inst/bench/tall-grid-mac-*.csv), no limit elsewhere.
.tall_max_default <- function(os = R.version$os, threads = .blas_threads())
{
    if (startsWith(os, "linux") && threads > 1L) 300
    else if (startsWith(os, "darwin")) 1e4
    else Inf
}

# Is the BLAS R's reference (netlib) BLAS? Its level-3 routines are plain
# loops, and the blocked QR then loses to base R's level-1 code (0.6-0.9x
# for QR, down to 0.4x for least squares, inst/bench/RESULTS.md). Judged
# from the library R loaded: R's own Rblas (the default on Windows and in
# CRAN's macOS build) or the Debian/Ubuntu netlib libblas. A BLAS that
# reports threads (OpenBLAS, FlexiBLAS, MKL, BLIS) or is named as an
# optimized one (Accelerate/vecLib, ATLAS, ...) is not. On Windows the
# BLAS cannot be identified, so Rblas.dll is assumed; anyone who replaced
# it sets options(blockqr.fast_blas = TRUE).
#
# An R configured with --disable-BLAS-shlib links its internal (reference)
# BLAS into libR itself, and then reports libR.so / libR.dylib as the BLAS.
# An empty path (BLAS unknown) off Windows is not taken as reference.
.blas_is_reference <- function(path = .blas_path(),
                               windows = .Platform$OS.type == "windows",
                               threads = .blas_threads())
{
    if (threads > 0L) return(FALSE)
    p <- tolower(path)
    if (grepl("veclib|accelerate|openblas|mkl|blis|atlas|flexiblas|armpl|goto",
              p)) return(FALSE)
    if (windows) return(TRUE)
    grepl("rblas", basename(p), fixed = TRUE) ||
        startsWith(basename(p), "libr.") ||
        grepl("/blas/libblas", p, fixed = TRUE) ||
        grepl("/libblas\\.(so|dylib)", p)
}

.blas_path <- function()
{
    p <- tryCatch(extSoftVersion()[["BLAS"]], error = function(e) "")
    if (is.null(p) || is.na(p)) "" else p
}

# Threads the BLAS will use: openblas_get_num_threads(),
# flexiblas_get_num_threads(), MKL_Get_Max_Threads() or
# bli_thread_get_num_threads(), whichever the loaded BLAS provides; -1 when
# none does (reference BLAS, Accelerate, Windows). Not cached, since the
# count can change at run time; the lookup costs about a microsecond.
.blas_threads <- function() .Call(C_blas_threads)

.check_nb <- function(nb)
{
    if (!is.numeric(nb) || length(nb) != 1L || !is.finite(nb) ||
        nb != round(nb) || nb < 1 || nb > 4096)
        stop("'nb' must be a single whole number between 1 and 4096")
    as.integer(nb)
}

.check_tol <- function(tol)
{
    if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol))
        stop("'tol' must be a single finite number")
    as.double(tol)
}

.check_qr_y <- function(qr, y, finite = TRUE, call = sys.call(-1L))
{
    if (!inherits(qr, "qr")) stop("argument is not a QR decomposition")
    if (isTRUE(attr(qr, "useLAPACK")) || is.complex(qr$qr))
        stop("only LINPACK-style (dqrdc2 / bqr) decompositions are supported")
    d <- dim(qr$qr)
    if (length(d) != 2L || !is.numeric(qr$qr))
        stop("invalid 'qr' component in the QR decomposition")
    if (length(qr$qraux) != d[2L])
        stop("'qraux' must have length ncol(qr$qr)")
    if (length(qr$rank) != 1L || is.na(qr$rank) || qr$rank < 0 ||
        qr$rank > min(d))
        stop("'rank' must be between 0 and min(dim(qr$qr))")
    n <- as.integer(nrow(qr$qr))
    if (NROW(y) != n) stop("'qr' and 'y' must have the same number of rows")
    # qr.qty() and qr.qy() refuse these ("NA/NaN/Inf in foreign function
    # call"); qr.coef() returns NA, so bqr_coef() passes finite = FALSE
    if (finite && !(is.numeric(y) || is.logical(y)) || finite && any(!is.finite(y)))
        stop(errorCondition("NA/NaN/Inf in 'y'", call = call))
    storage.mode(y) <- "double"
    y
}

# The 'qr' matrix as doubles (a hand-made object may hold integers); the C
# code reads it with REAL().
.qr_double <- function(qr)
{
    q <- qr$qr
    if (!is.double(q)) storage.mode(q) <- "double"
    q
}

#' Blocked application of Q and Q^T, and least-squares coefficients
#'
#' Blocked (compact WY, level-3 BLAS) equivalents of [qr.qty()],
#' [qr.qy()] and [qr.coef()] for a LINPACK-format decomposition from
#' [bqr()] or `qr(LAPACK = FALSE)`. They use the same reflectors as
#' LINPACK's `dqrsl`: the first `min(rank, n - 1)`, skipping those with
#' `qraux == 0`. They pay off for many right-hand sides.
#'
#' @param qr a LINPACK-style `"qr"` object.
#' @param y a numeric vector or matrix with `nrow(qr$qr)` rows.
#' @param nb block size. Defaults to `getOption("blockqr.nb", 32)`.
#' @return As the corresponding base function.
#' @examples
#' x <- matrix(rnorm(500 * 40), 500, 40)
#' Y <- matrix(rnorm(500 * 10), 500, 10)
#' q <- bqr(x)
#' all.equal(bqr_qty(q, Y), qr.qty(q, Y))
#' all.equal(bqr_coef(q, Y), qr.coef(q, Y))
#' @name bqr_qty
NULL

#' @rdname bqr_qty
#' @export
bqr_qty <- function(qr, y, nb = getOption("blockqr.nb", 32L))
{
    nb <- .check_nb(nb)
    y <- .check_qr_y(qr, y)
    .Call(C_bqr_qy, .qr_double(qr), as.double(qr$qraux), as.integer(qr$rank), y,
          TRUE, as.integer(nb))
}

#' @rdname bqr_qty
#' @export
bqr_qy <- function(qr, y, nb = getOption("blockqr.nb", 32L))
{
    nb <- .check_nb(nb)
    y <- .check_qr_y(qr, y)
    .Call(C_bqr_qy, .qr_double(qr), as.double(qr$qraux), as.integer(qr$rank), y,
          FALSE, as.integer(nb))
}

#' @rdname bqr_qty
#' @export
bqr_coef <- function(qr, y, nb = getOption("blockqr.nb", 32L))
{
    nb <- .check_nb(nb)
    im <- is.matrix(y)
    y <- .check_qr_y(qr, if (im) y else as.matrix(y), finite = FALSE)
    p <- ncol(qr$qr); k <- as.integer(qr$rank); ny <- ncol(y)
    coef <- matrix(NA_real_, p, ny)
    if (p > 0L && k > 0L) {
        qty <- .Call(C_bqr_qy, .qr_double(qr), as.double(qr$qraux), k, y, TRUE,
                     as.integer(nb))
        R <- qr$qr[seq_len(k), seq_len(k), drop = FALSE]
        if (any(diag(R) == 0)) stop("exact singularity in 'qr.coef'")
        b <- backsolve(R, qty[seq_len(k), , drop = FALSE])
        coef[qr$pivot[seq_len(k)], ] <- b
    }
    if (!is.null(nam <- colnames(qr$qr)))
        rownames(coef)[qr$pivot] <- nam
    if (im && !is.null(nam <- colnames(y))) colnames(coef) <- nam
    if (im) coef else drop(coef)
}

#' Least-squares fit with the blocked QR (a `.lm.fit()` equivalent)
#'
#' `bqr_lm_fit()` returns the same list as [.lm.fit()] (the C routine
#' `Cdqrls` used by `lm.fit()` and `glm.fit()`): `qr`, `coefficients`
#' (in pivoted order, zero beyond the rank), `residuals`, `effects`,
#' `rank`, `pivot`, `qraux`, `tol` and `pivoted`.
#'
#' @param x design matrix (finite values only).
#' @param y response vector or matrix (finite values only).
#' @param tol tolerance for the rank decision.
#' @param nb block size. Defaults to `getOption("blockqr.nb", 32)`.
#' @param path see [bqr()].
#' @return A list, see Description.
#' @examples
#' x <- cbind(1, matrix(rnorm(300 * 10), 300))
#' y <- rnorm(300)
#' z <- bqr_lm_fit(x, y, path = "blocked")
#' all.equal(z$coefficients, .lm.fit(x, y)$coefficients)
#' @export
bqr_lm_fit <- function(x, y, tol = 1e-07, nb = getOption("blockqr.nb", 32L),
                       path = getOption("blockqr.path", "auto"))
{
    path <- .check_path(path)
    .lm_fit_route(x, y, tol, nb, path, "bqr_lm_fit")
}

.lm_fit_route <- function(x, y, tol, nb, path, who)
{
    tol <- .check_tol(tol)
    nb <- .check_nb(nb)
    d <- dim(x)
    if (path == "base" ||
        (path == "auto" && length(d) == 2L && !bqr_use_blocked(d[1L], d[2L]))) {
        .route(path, who, "base R (.lm.fit)")
        return(.lm.fit(x, y, tol = tol))
    }
    .route(path, who, "blocked QR")
    .Call(C_bqr_lmfit, x, y, tol, as.integer(nb))
}

# internal: the Cdqrls replacement used by bqr_lm.fit / bqr_glm.fit. The
# verbose message names the model-fitting function the user called; it is
# looked up only when options(blockqr.verbose = TRUE).
.bqr_cdqrls <- function(x, y, tol)
{
    path <- getOption("blockqr.path", "auto")
    if (!is.character(path) || length(path) != 1L ||
        !(path %in% c("auto", "blocked", "base")))
        path <- .check_path(path, call = .route_caller()$call)
    who <- if (identical(path, "auto") && isTRUE(getOption("blockqr.verbose")))
        .route_caller()$name %||% "bqr_lm.fit" else ""
    .lm_fit_route(x, y, tol, getOption("blockqr.nb", 32L), path, who)
}
