# Random differential tests: generate many random inputs, with missing
# values, infinities, ties, constant columns, huge offsets and degenerate
# shapes, and compare every result (values, NA pattern, attributes,
# warnings and errors) with base R.
#
# The number of random cases per function is BLOCKQR_FUZZ_N (default 25,
# so the suite stays fast on CRAN); validation/fuzz.R runs thousands.
# Every failure reports its seed, so it can be replayed with fuzz_case().

fuzz_n <- function() {
    n <- suppressWarnings(as.integer(Sys.getenv("BLOCKQR_FUZZ_N", "25")))
    if (is.na(n) || n < 1L) 25L else n
}
fuzz_seed0 <- function() {
    s <- suppressWarnings(as.integer(Sys.getenv("BLOCKQR_FUZZ_SEED", "1")))
    if (is.na(s)) 1L else s
}

for_seeds <- function(body) {
    s0 <- fuzz_seed0()
    for (s in s0 + seq_len(fuzz_n()) - 1L) {
        set.seed(s)
        body(s)
    }
}

fuzz_mat <- function(n = sample(c(0, 1, 2, 3, 5, 17, 60, 257), 1),
                     p = sample(c(1, 2, 3, 7, 33), 1),
                     na = sample(c(0, 0, 0.01, 0.1, 0.5), 1),
                     inf = sample(c(0, 0, 0, 0.01), 1)) {
    kind <- sample(c("normal", "ties", "offset", "mixed", "binary"), 1)
    v <- switch(kind,
        normal = rnorm(n * p),
        ties   = sample(-3:3, n * p, TRUE),
        offset = 1e8 + rnorm(n * p),
        mixed  = rnorm(n * p) * 10^sample(-3:6, n * p, TRUE),
        binary = rbinom(n * p, 1, 0.3))
    x <- matrix(as.double(v), n, p)
    if (n > 0 && p > 0) {
        if (runif(1) < 0.2) x[, sample(p, 1)] <- x[1, 1]          # constant column
        if (runif(1) < 0.1 && n > 1) x[2, ] <- x[1, ]             # duplicate row
        if (p > 1 && runif(1) < 0.1) x[, 2] <- 2 * x[, 1]         # collinear column
        k <- rbinom(1, n * p, na)
        if (k > 0) x[sample(n * p, k)] <- sample(c(NA, NaN), k, TRUE)
        k <- rbinom(1, n * p, inf)
        if (k > 0) x[sample(n * p, k)] <- sample(c(Inf, -Inf), k, TRUE)
    }
    if (runif(1) < 0.3 && p > 0)
        colnames(x) <- paste0("v", seq_len(p))
    if (runif(1) < 0.2 && n > 0)
        rownames(x) <- paste0("r", seq_len(n))
    x
}

# Run f(), recording its value or error message and its warnings.
capture_all <- function(f) {
    w <- character()
    v <- withCallingHandlers(
        tryCatch(f(), error = function(e) structure(conditionMessage(e), class = "fuzz_err")),
        warning = function(w_) {
            w <<- c(w, conditionMessage(w_))
            invokeRestart("muffleWarning")
        })
    list(v = v, w = w)
}

# NULL when the results agree, otherwise a description of the difference.
# 'tol' is relative to the largest finite absolute value of the base result.
fuzz_diff <- function(base_f, fast_f, tol, warnings = TRUE, ignore_attr = character()) {
    a <- capture_all(base_f)
    b <- capture_all(fast_f)
    if (inherits(a$v, "fuzz_err") || inherits(b$v, "fuzz_err")) {
        if (identical(unclass(a$v), unclass(b$v))) return(NULL)
        return(paste("error mismatch:", format(unclass(a$v)), "|", format(unclass(b$v))))
    }
    if (warnings && !identical(a$w, b$w))
        return(paste("warnings:", paste(a$w, collapse = "; "), "|", paste(b$w, collapse = "; ")))
    strip <- function(v) { attributes(v)[ignore_attr] <- NULL; attributes(v) }
    if (!identical(strip(a$v), strip(b$v)))
        return("attributes differ")
    av <- unclass(a$v); bv <- unclass(b$v)
    if (is.list(av)) return(NULL)
    if (!identical(is.na(av), is.na(bv))) return("NA pattern differs")
    if (!identical(is.nan(av), is.nan(bv))) return("NaN pattern differs")
    fin <- is.finite(av)
    if (!identical(av[!fin & !is.na(av)], bv[!fin & !is.na(bv)]))
        return("infinities differ")
    if (!any(fin)) return(NULL)
    scale <- max(abs(av[fin]), .Machine$double.xmin)
    err <- max(abs(av[fin] - bv[fin])) / scale
    if (err > tol) return(sprintf("max relative difference %.3g > %.3g", err, tol))
    NULL
}

expect_no_diff <- function(d, info) {
    expect(is.null(d), paste(info, d, sep = ": "))
}

uses <- c("everything", "all.obs", "complete.obs", "na.or.complete",
          "pairwise.complete.obs")

test_that("bcor(), bcov() and bvar() agree with base R on random data", {
    for_seeds(function(s) {
        x <- fuzz_mat(inf = 0)
        y <- if (runif(1) < 0.3) fuzz_mat(n = nrow(x), inf = 0) else NULL
        u <- sample(uses, 1)
        m <- sample(c("pearson", "spearman", "kendall"), 1)
        offset <- isTRUE(abs(mean(x, na.rm = TRUE)) > 1e6)
        # Pearson on data with a huge offset: base R's own error is ~1e-8
        tol <- if (m == "kendall") 0 else if (offset) 1e-6 else 1e-10
        # base R reads uninitialized memory for this one case and warns
        # at random (see the Compatibility article)
        warn <- !(m == "kendall" && u == "everything" && is.null(y) && anyNA(x))
        info <- sprintf("seed %d: %s %s %dx%d%s", s, m, u, nrow(x), ncol(x),
                        if (is.null(y)) "" else " with y")
        expect_no_diff(fuzz_diff(function() cor(x, y, use = u, method = m),
                                 function() bcor(x, y, use = u, method = m, path = "blocked"),
                                 tol, warn), paste("cor", info))
        expect_no_diff(fuzz_diff(function() cov(x, y, use = u, method = m),
                                 function() bcov(x, y, use = u, method = m, path = "blocked"),
                                 tol, warn), paste("cov", info))
        if (m == "pearson")
            expect_no_diff(fuzz_diff(function() var(x, y, use = u),
                                     function() bvar(x, y, use = u, path = "blocked"),
                                     tol), paste("var", info))
    })
})

test_that("bdist() agrees with base R on random data", {
    methods <- c("euclidean", "maximum", "manhattan", "canberra", "binary",
                 "minkowski")
    for_seeds(function(s) {
        x <- fuzz_mat(n = sample(c(0, 1, 2, 3, 17, 80, 150), 1),
                      p = sample(c(1, 2, 5, 30, 70), 1))
        m <- sample(methods, 1)
        p <- sample(c(1, 1.5, 3), 1)
        diag <- runif(1) < 0.2; upper <- runif(1) < 0.2
        gram <- sample(c(2, 1e9), 1)  # with and without the Gram shortcut
        tol <- if (m == "binary") 0 else 1e-10
        info <- sprintf("seed %d: %s %dx%d gram_min %g", s, m, nrow(x), ncol(x), gram)
        expect_no_diff(fuzz_diff(
            function() dist(x, m, diag = diag, upper = upper, p = p),
            function() with_opt(list(blockqr.dist_gram_min = gram),
                bdist(x, m, diag = diag, upper = upper, p = p, path = "blocked")),
            tol, ignore_attr = "call"), info)
    })
})

test_that("bscale() agrees with base R bit for bit on random data", {
    for_seeds(function(s) {
        x <- fuzz_mat()
        p <- ncol(x)
        ctr <- sample(list(TRUE, FALSE, rnorm(p)), 1)[[1]]
        scl <- sample(list(TRUE, FALSE, abs(rnorm(p)) + 0.1), 1)[[1]]
        info <- sprintf("seed %d: %dx%d", s, nrow(x), p)
        expect_no_diff(fuzz_diff(function() scale(x, ctr, scl),
                                 function() bscale(x, ctr, scl, path = "blocked"),
                                 0), info)
    })
})

test_that("bacf() agrees with base R on random series", {
    for_seeds(function(s) {
        n <- sample(c(2, 5, 40, 300, 2000), 1)
        k <- sample(1:3, 1)
        x <- matrix(cumsum(rnorm(n * k)) + rnorm(n * k), n, k)
        if (runif(1) < 0.4) x[sample(n * k, max(1, n * k %/% 20))] <- NA
        lag <- sample(c(1, 5, 50, 300), 1)
        lag <- min(lag, n - 1)
        type <- sample(c("correlation", "covariance"), 1)
        demean <- runif(1) < 0.8
        info <- sprintf("seed %d: n %d series %d lag %d %s", s, n, k, lag, type)
        for (p in c("blocked", "auto"))
            expect_no_diff(fuzz_diff(
                function() acf(x, lag.max = lag, type = type, plot = FALSE,
                               na.action = na.pass, demean = demean)$acf,
                function() bacf(x, lag.max = lag, type = type, plot = FALSE,
                                na.action = na.pass, demean = demean, path = p)$acf,
                1e-10), paste(info, p))
    })
})

test_that("bfilter() agrees with base R bit for bit on random series", {
    for_seeds(function(s) {
        n <- sample(c(1, 3, 50, 1000, 5000), 1)
        x <- rnorm(n) * 10^sample(0:6, 1)
        if (runif(1) < 0.4) x[sample(n, max(1, n %/% 50))] <- sample(c(NA, NaN, Inf), 1)
        k <- sample(c(1, 2, 3, 8, 31, 300), 1)
        if (k > n && runif(1) < 0.7) k <- n
        f <- rnorm(k)
        if (runif(1) < 0.1) f[sample(k, 1)] <- NA
        sides <- sample(1:2, 1); circ <- runif(1) < 0.3
        xts <- if (runif(1) < 0.3) ts(x, start = 1990, frequency = 12) else x
        info <- sprintf("seed %d: n %d k %d sides %d circular %s", s, n, k, sides, circ)
        expect_no_diff(fuzz_diff(
            function() stats::filter(xts, f, sides = sides, circular = circ),
            function() bfilter(xts, f, sides = sides, circular = circ, path = "blocked"),
            0), info)
    })
})

test_that("bqr() makes the same pivoting decisions as qr() on random designs", {
    for_seeds(function(s) {
        n <- sample(c(1, 2, 10, 50, 200), 1)
        p <- sample(c(1, 3, 10, 40, 70), 1)
        x <- matrix(rnorm(n * p) * 10^sample(-2:2, 1), n, p)
        # make some columns depend on earlier ones, exactly or nearly
        for (j in seq_len(p)[-1])
            if (runif(1) < 0.2) {
                src <- sample(j - 1, min(j - 1, 2))
                x[, j] <- x[, src, drop = FALSE] %*% rnorm(length(src)) +
                    sample(c(0, 0, 1e-9, 1e-5), 1) * rnorm(n)
            }
        if (runif(1) < 0.1) x[, sample(p, 1)] <- 0
        nb <- sample(c(1L, 2L, 7L, 32L), 1)
        a <- qr(x); b <- bqr(x, nb = nb, path = "blocked")
        info <- sprintf("seed %d: %dx%d nb %d", s, n, p, nb)
        expect_identical(b$rank, a$rank, info = info)
        expect_identical(b$pivot, a$pivot, info = info)
        k <- a$rank
        if (k > 0) {
            y <- rnorm(n)
            # rounding error in fitted values grows with the condition
            # number of the columns kept, in base R and in bqr() alike
            kap <- kappa(x[, a$pivot[seq_len(k)], drop = FALSE], exact = TRUE)
            expect_no_diff(fuzz_diff(function() qr.fitted(a, y),
                                     function() qr.fitted(b, y),
                                     max(1e-8, 1e-13 * kap)), info)
        }
    })
})

test_that("blm() matches lm() on random rank-deficient designs", {
    for_seeds(function(s) {
        n <- sample(c(5, 30, 200), 1)
        d <- data.frame(y = rnorm(n), a = rnorm(n), b = rnorm(n),
                        f = factor(sample(rep_len(letters[1:sample(2:4, 1)], n))))
        d$c <- d$a + sample(c(0, 1e-12, 1), 1) * d$b
        if (runif(1) < 0.2) d$y[sample(n, 1)] <- NA
        if (nlevels(droplevels(d$f[!is.na(d$y)])) < 2) d$y[] <- d$y[!is.na(d$y)][1]
        w <- if (runif(1) < 0.3) runif(n) else NULL
        fo <- sample(c(y ~ a + b + c, y ~ f + a + c, y ~ a * f + c + b), 1)[[1]]
        a <- lm(fo, d, weights = w); b <- blm(fo, d, weights = w)
        info <- sprintf("seed %d: n %d %s", s, n, deparse(fo))
        expect_identical(is.na(coef(b)), is.na(coef(a)), info = info)
        expect_equal(coef(b), coef(a), tolerance = 1e-8, info = info)
        expect_equal(residuals(b), residuals(a), tolerance = 1e-8, info = info)
        aa <- capture_all(function() anova(a)); ab <- capture_all(function() anova(b))
        expect_identical(ab$w, aa$w, info = info)
        expect_equal(ab$v, aa$v, tolerance = 1e-8, info = info)
    })
})
