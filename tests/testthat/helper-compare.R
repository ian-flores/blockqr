# Compare bqr() against base::qr(LAPACK = FALSE) for one design.
#
# What must match:
#   - rank, pivot: identical
#   - qr[, 1:rank] (R11, R12 rows and the Householder vectors of the
#     accepted columns), qraux[1:rank]: all.equal at 'tol'
#   - qr.coef, qr.fitted, qr.resid, qr.qty, qr.qy, qr.R, qr.Q via the
#     *base* functions applied to the bqr object
# Columns rank+1..p of $qr (the R22 block) are rounding noise in both
# algorithms (their norm is < tol relative to the original column), so
# they are only required to be small, not equal; see README.
expect_bqr_matches <- function(x, tol = 1e-7, nb = 32L, rtol = 1e-10,
                               y = NULL, info = "") {
    a <- qr(x, tol = tol)
    b <- bqr(x, tol = tol, nb = nb)
    expect_s3_class(b, "qr")
    expect_identical(names(b), names(a), info = info)
    expect_identical(b$rank, a$rank, info = info)
    expect_identical(b$pivot, a$pivot, info = info)
    expect_identical(dimnames(b$qr), dimnames(a$qr), info = info)
    k <- a$rank
    n <- nrow(x); p <- ncol(x)
    if (k > 0) {
        expect_equal(b$qr[, seq_len(k), drop = FALSE],
                     a$qr[, seq_len(k), drop = FALSE],
                     tolerance = rtol, info = info)
        expect_equal(b$qraux[seq_len(k)], a$qraux[seq_len(k)],
                     tolerance = rtol, info = info)
    }
    if (k < p && k < n) {
        # R22 block: each rejected column had remaining norm < tol times
        # its original norm, and later reflectors are orthogonal
        r22 <- b$qr[(k + 1):n, (k + 1):p, drop = FALSE]
        cn <- sqrt(colSums(x^2))
        expect_lt(max(abs(r22[upper.tri(r22, diag = TRUE)])),
                  2 * max(tol, 1e-6) * max(1, cn))
    }
    if (is.null(y)) y <- cbind(rnorm(n), rnorm(n))
    if (n > 0 && p > 0) {
        expect_equal(qr.coef(b, y), qr.coef(a, y), tolerance = rtol, info = info)
        expect_identical(is.na(qr.coef(b, y)), is.na(qr.coef(a, y)), info = info)
        expect_equal(qr.fitted(b, y), qr.fitted(a, y), tolerance = rtol, info = info)
        expect_equal(qr.resid(b, y), qr.resid(a, y), tolerance = rtol, info = info)
        expect_equal(qr.qty(b, y), qr.qty(a, y), tolerance = rtol, info = info)
        expect_equal(qr.qy(b, y), qr.qy(a, y), tolerance = rtol, info = info)
        if (k > 0) {
            expect_equal(qr.Q(b), qr.Q(a), tolerance = rtol, info = info)
            expect_equal(qr.R(b)[seq_len(k), ], qr.R(a)[seq_len(k), ],
                         tolerance = rtol, info = info)
        }
        # blocked Q^T / Q / coef agree with base
        expect_equal(bqr_qty(b, y, nb = nb), qr.qty(a, y), tolerance = rtol, info = info)
        expect_equal(bqr_qy(b, y, nb = nb), qr.qy(a, y), tolerance = rtol, info = info)
        expect_equal(bqr_coef(b, y, nb = nb), qr.coef(a, y), tolerance = rtol, info = info)
        expect_equal(bqr_coef(b, y[, 1], nb = nb), qr.coef(a, y[, 1]), tolerance = rtol, info = info)
    }
    invisible(b)
}

# Evaluate 'expr'; an error becomes its message, with class "err".
capture_err <- function(expr)
    tryCatch(expr, error = function(e) structure(conditionMessage(e), class = "err"))

# Run f(): its value (or error, as in capture_err()) and the messages of
# the warnings it raised, which are muffled.
capture_all <- function(f) {
    w <- character()
    v <- withCallingHandlers(capture_err(f()), warning = function(c) {
        w <<- c(w, conditionMessage(c))
        invokeRestart("muffleWarning")
    })
    list(v = v, w = w)
}

# The function named in the call of the first warning or error that 'expr'
# raises, or NA.
cond_head <- function(expr) {
    c <- tryCatch(expr, warning = identity, error = identity)
    if (inherits(c, "condition")) deparse(conditionCall(c)[[1L]]) else NA_character_
}

# How two results from capture_all(), base R's (a) and blockqr's (b),
# differ: NULL if they agree, else a description. They agree if they raise
# the same error, or else the same warnings (if 'warnings'), and have
# identical attributes (but 'ignore_attr'), NA/NaN pattern and infinities,
# and finite values that are all.equal() at 'tol', or with max_scale = TRUE
# differ by at most 'tol' times the largest finite absolute value of a.
result_diff <- function(a, b, tol, warnings = TRUE, ignore_attr = character(),
                        max_scale = FALSE) {
    if (inherits(a$v, "err") || inherits(b$v, "err")) {
        if (identical(unclass(a$v), unclass(b$v))) return(NULL)
        msg <- function(v) if (inherits(v, "err")) unclass(v) else "(no error)"
        return(paste("error mismatch:", msg(a$v), "|", msg(b$v)))
    }
    if (warnings && !identical(a$w, b$w))
        return(paste("warnings:", paste(a$w, collapse = "; "), "|", paste(b$w, collapse = "; ")))
    strip <- function(v) { attributes(v)[ignore_attr] <- NULL; attributes(v) }
    if (!identical(strip(a$v), strip(b$v)))
        return("attributes differ")
    av <- unclass(a$v); bv <- unclass(b$v)
    if (!identical(is.na(av), is.na(bv))) return("NA pattern differs")
    if (!identical(is.nan(av), is.nan(bv))) return("NaN pattern differs")
    fin <- is.finite(av)
    if (!identical(av[!fin & !is.na(av)], bv[!fin & !is.na(bv)]))
        return("infinities differ")
    if (!any(fin)) return(NULL)
    if (max_scale) {
        err <- max(abs(av[fin] - bv[fin])) / max(abs(av[fin]), .Machine$double.xmin)
        if (err > tol) return(sprintf("max relative difference %.3g > %.3g", err, tol))
    } else {
        eq <- all.equal(bv[fin], av[fin], tolerance = tol)
        if (!isTRUE(eq)) return(paste(eq, collapse = "; "))
    }
    NULL
}

# One expectation: base_f() and fast_f() agree, as result_diff() decides.
expect_same_result <- function(base_f, fast_f, tol, info = "", ...) {
    d <- result_diff(capture_all(base_f), capture_all(fast_f), tol, ...)
    expect(is.null(d), paste(info, d, sep = ": "))
}
