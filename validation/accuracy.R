# How close are base R and blockqr to the exact answer?
#
#   Rscript validation/accuracy.R [output.csv]
#
# On inputs chosen to lose digits (large offsets, nearly equal rows, long
# filters next to huge values, an ill-conditioned regression), compute the
# exact result with 256-bit floating point (Rmpfr) and report the error of
# base R and of blockqr against it. "Same results as base R" only says the
# two agree; this says whether either is accurate, and whether blockqr's
# faster formulas ever lose more digits than base R.
#
# The error is the largest elementwise difference from the exact result,
# divided by the largest exact value (so 1e-16 is full double precision).

suppressPackageStartupMessages({
    library(blockqr)
    library(Rmpfr)
})
out <- commandArgs(trailingOnly = TRUE)[1L]
PREC <- 256

err <- function(v, exact) {
    v <- as.numeric(v); ex <- as.numeric(exact)
    ok <- is.finite(ex)
    max(abs(v[ok] - ex[ok])) / max(abs(ex[ok]))
}
mp <- function(x) mpfr(x, PREC)

# exact Pearson correlation matrix (complete data)
exact_cor <- function(x) {
    p <- ncol(x); r <- matrix(NA_real_, p, p)
    xc <- lapply(seq_len(p), function(j) { v <- mp(x[, j]); v - mean(v) })
    ss <- vapply(xc, function(v) as.numeric(sqrt(sum(v * v))), 0)
    ssm <- lapply(xc, function(v) sqrt(sum(v * v)))
    for (i in seq_len(p)) for (j in seq_len(i)) {
        r[i, j] <- r[j, i] <- as.numeric(sum(xc[[i]] * xc[[j]]) / (ssm[[i]] * ssm[[j]]))
    }
    r
}

# exact pairwise-complete correlation for one pair
exact_pair <- function(a, b) {
    ok <- !is.na(a) & !is.na(b)
    a <- mp(a[ok]); b <- mp(b[ok])
    a <- a - mean(a); b <- b - mean(b)
    as.numeric(sum(a * b) / sqrt(sum(a * a) * sum(b * b)))
}

exact_dist <- function(x) {
    n <- nrow(x); d <- numeric(n * (n - 1) / 2); k <- 0
    X <- lapply(seq_len(n), function(i) mp(x[i, ]))
    for (j in seq_len(n - 1)) for (i in (j + 1):n) {
        k <- k + 1; v <- X[[i]] - X[[j]]
        d[k] <- as.numeric(sqrt(sum(v * v)))
    }
    d
}

exact_acf <- function(x, lag) {
    v <- mp(x); n <- length(x); v <- v - mean(v)
    c0 <- sum(v * v) / n
    vapply(0:lag, function(h) as.numeric(sum(v[1:(n - h)] * v[(1 + h):n]) / n / c0), 0)
}

exact_filter <- function(x, f) {
    n <- length(x); k <- length(f); o <- k %/% 2
    X <- mp(x); F <- mp(f); y <- rep(NA_real_, n)
    for (i in (o + 1):(n - k + o + 1)) y[i] <- as.numeric(sum(F * X[i + o - 0:(k - 1)]))
    y
}

exact_lm <- function(X, y) {
    # normal equations in 256 bits: cond(X)^2 ~ 1e16 still leaves ~60 digits
    # (Gaussian elimination with partial pivoting, all in 256 bits)
    p <- ncol(X)
    cols <- lapply(seq_len(p), function(j) mp(X[, j]))
    ym <- mp(y)
    A <- vector("list", p * p); b <- vector("list", p)
    for (i in seq_len(p)) {
        b[[i]] <- sum(cols[[i]] * ym)
        for (j in seq_len(p)) A[[i + (j - 1) * p]] <- sum(cols[[i]] * cols[[j]])
    }
    at <- function(i, j) A[[i + (j - 1) * p]]
    for (k in seq_len(p)) {
        piv <- k - 1 + which.max(vapply(k:p, function(i) abs(as.numeric(at(i, k))), 0))
        if (piv != k) {
            for (j in seq_len(p)) { t <- at(k, j); A[[k + (j - 1) * p]] <- at(piv, j); A[[piv + (j - 1) * p]] <- t }
            t <- b[[k]]; b[[k]] <- b[[piv]]; b[[piv]] <- t
        }
        if (k < p) for (i in (k + 1):p) {
            m <- at(i, k) / at(k, k)
            for (j in k:p) A[[i + (j - 1) * p]] <- at(i, j) - m * at(k, j)
            b[[i]] <- b[[i]] - m * b[[k]]
        }
    }
    x <- vector("list", p)
    for (k in p:1) {
        s <- b[[k]]
        if (k < p) for (j in (k + 1):p) s <- s - at(k, j) * x[[j]]
        x[[k]] <- s / at(k, k)
    }
    vapply(x, as.numeric, 0)
}

rows <- list()
add <- function(fun, case, base, fast, exact) {
    rows[[length(rows) + 1L]] <<- data.frame(
        fun = fun, case = case, base_err = err(base, exact),
        blockqr_err = err(fast, exact), identical = identical(base, fast))
    cat(sprintf("%-8s %-45s base %.1e  blockqr %.1e\n", fun, case,
                err(base, exact), err(fast, exact)))
}

set.seed(42)
for (off in c(0, 1e4, 1e8)) {
    z <- matrix(rnorm(2000 * 4), 2000)
    x <- z + off
    x[, 2] <- x[, 1] + 1e-3 * z[, 2]        # two nearly identical columns
    ex <- exact_cor(x)
    add("cor", sprintf("2000 x 4, offset %g", off), cor(x),
        bcor(x, path = "blocked"), ex)
    xn <- x; xn[sample(length(x), 400)] <- NA
    exn <- outer(1:4, 1:4, Vectorize(function(i, j) exact_pair(xn[, i], xn[, j])))
    add("cor", sprintf("pairwise, 10%% NA, offset %g", off),
        cor(xn, use = "pairwise"), bcor(xn, use = "pairwise", path = "blocked"), exn)
}

for (off in c(0, 1e3, 1e6)) {
    base_row <- rnorm(40) + off
    x <- t(replicate(120, base_row + 1e-6 * rnorm(40)))  # nearly equal rows
    ex <- exact_dist(x)
    add("dist", sprintf("120 close rows, offset %g (Gram path)", off),
        dist(x), with_gram <- {
            o <- options(blockqr.dist_gram_min = 2); on.exit(options(o))
            r <- bdist(x, threads = 1, path = "blocked"); options(o); r
        }, ex)
}

for (off in c(0, 1e6)) {
    s <- as.numeric(arima.sim(list(ar = 0.9), 20000)) + off
    ex <- exact_acf(s, 300)
    add("acf", sprintf("n 20000, 300 lags, offset %g (FFT)", off),
        acf(s, 300, plot = FALSE)$acf, bacf(s, 300, plot = FALSE, path = "blocked")$acf, ex)
}

s <- rnorm(5000) * 10^sample(0:8, 5000, TRUE)
f <- rnorm(101)
add("filter", "n 5000, 101 terms, values 1 to 1e8", stats::filter(s, f),
    bfilter(s, f, path = "blocked"), exact_filter(s, f))

x <- matrix(rnorm(3000 * 6), 3000) * 1e6 + 1e9
add("scale", "3000 x 6, offset 1e9", scale(x), bscale(x, path = "blocked"),
    {
        r <- matrix(0, 3000, 6)
        for (j in 1:6) { v <- mp(x[, j]); v <- v - mean(v); r[, j] <- as.numeric(v / sqrt(sum(v * v) / 2999)) }
        r
    })

data(longley)
X <- cbind(1, as.matrix(longley[, 1:6]))
y <- longley$Employed
add("lm", "Longley (condition number ~ 5e9)", qr.coef(qr(X), y),
    qr.coef(bqr(X, path = "blocked"), y), exact_lm(X, y))
add("lm", "Longley, panel = \"level1\"", qr.coef(qr(X), y),
    qr.coef(bqr(X, path = "blocked", panel = "level1"), y), exact_lm(X, y))
tt <- seq(0, 1, length.out = 500)
X <- outer(tt, 0:9, `^`); y <- sin(4 * tt) + rnorm(500, sd = 1e-3)
add("lm", "degree-9 polynomial on [0, 1]", qr.coef(qr(X), y),
    qr.coef(bqr(X, path = "blocked"), y), exact_lm(X, y))
add("lm", "degree-9 polynomial, panel = \"level1\"", qr.coef(qr(X), y),
    qr.coef(bqr(X, path = "blocked", panel = "level1"), y), exact_lm(X, y))

res <- do.call(rbind, rows)
res$ratio <- res$blockqr_err / pmax(res$base_err, 1e-300)
print(res, digits = 3)
if (!is.na(out)) write.csv(res, out, row.names = FALSE)
