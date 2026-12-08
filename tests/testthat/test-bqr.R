set.seed(20261129)

test_that("random full-rank matrices match base::qr", {
    dims <- list(c(10, 3), c(100, 10), c(200, 31), c(200, 32), c(200, 33),
                 c(300, 64), c(300, 65), c(500, 100), c(150, 150),
                 c(97, 97), c(64, 64), c(1000, 70))
    for (d in dims) for (nb in c(1L, 7L, 16L, 32L, 64L)) {
        x <- matrix(rnorm(d[1] * d[2]), d[1], d[2])
        expect_bqr_matches(x, nb = nb, info = paste(d[1], d[2], nb))
    }
})

test_that("wide matrices (n < p) match", {
    for (d in list(c(5, 8), c(40, 100), c(33, 70), c(1, 5))) {
        x <- matrix(rnorm(d[1] * d[2]), d[1], d[2])
        for (nb in c(4L, 32L)) expect_bqr_matches(x, nb = nb, info = paste(d, collapse = "x"))
    }
})

test_that("degenerate shapes: p = 1, n = 1, empty", {
    expect_bqr_matches(matrix(rnorm(20), 20, 1))
    expect_bqr_matches(matrix(rnorm(5), 1, 5))
    expect_bqr_matches(matrix(3, 1, 1))
    expect_bqr_matches(matrix(0, 4, 1))
    expect_bqr_matches(matrix(0, 3, 3))
    for (x in list(matrix(0, 0, 3), matrix(0, 3, 0), matrix(0, 0, 0))) {
        a <- qr(x); b <- bqr(x)
        expect_identical(unclass(b)[c("rank", "pivot")], unclass(a)[c("rank", "pivot")])
        expect_identical(dim(b$qr), dim(a$qr))
    }
})

test_that("exactly collinear designs: duplicated columns and combinations", {
    n <- 200; p <- 90
    base <- matrix(rnorm(n * p), n, p)
    mk <- list(
        start  = function(x) { x[, 1] <- x[, 2]; x },
        start2 = function(x) { x[, 1] <- x[, 5] + x[, 6]; x[, 2] <- 0; x },
        middle = function(x) { x[, 40] <- x[, 3] - 2 * x[, 10]; x[, 41] <- x[, 40]; x },
        panel_edge = function(x) { x[, 32] <- x[, 31]; x[, 33] <- x[, 1]; x[, 64] <- x[, 2] + x[, 63]; x },
        end    = function(x) { x[, p] <- x[, 1] + x[, 2] + x[, 3]; x[, p - 1] <- x[, 7]; x },
        many   = function(x) { x[, seq(2, p, by = 3)] <- x[, seq(1, p, by = 3)][, seq_along(seq(2, p, by = 3))]; x },
        scaled_dup = function(x) { x[, 20] <- 1e6 * x[, 21]; x[, 50] <- 1e-6 * x[, 49]; x }
    )
    for (nm in names(mk)) for (nb in c(1L, 8L, 16L, 32L, 64L)) {
        x <- mk[[nm]](base)
        b <- expect_bqr_matches(x, nb = nb, info = paste(nm, nb))
        expect_lt(b$rank, p)
    }
})

test_that("zero columns at start, middle, end", {
    x <- matrix(rnorm(100 * 40), 100, 40)
    x[, c(1, 17, 33, 40)] <- 0
    for (nb in c(1L, 4L, 16L, 32L)) expect_bqr_matches(x, nb = nb, info = nb)
})

test_that("near-collinear designs at 1e-3 .. 1e-10", {
    n <- 300; p <- 60
    for (eps in 10^-(3:10)) {
        x <- matrix(rnorm(n * p), n, p)
        x[, 10] <- x[, 9] + eps * rnorm(n)
        x[, 45] <- x[, 1] - x[, 2] + eps * rnorm(n)
        x[, 33] <- x[, 32] + eps * rnorm(n)
        for (nb in c(8L, 32L)) {
            # rtol relaxed for very ill-conditioned (but full-rank) cases:
            # agreement is then bounded by cond(R) * eps_machine
            rt <- min(1e-6, max(1e-10, 100 * .Machine$double.eps / eps))
            expect_bqr_matches(x, nb = nb, rtol = rt, info = paste(eps, nb))
        }
    }
})

test_that("tol argument is respected", {
    n <- 200; p <- 40
    x <- matrix(rnorm(n * p), n, p)
    x[, 7] <- x[, 6] + 1e-5 * rnorm(n)
    for (tol in c(1e-7, 1e-4, 1e-3, 0.5)) {
        expect_bqr_matches(x, tol = tol, nb = 16L, rtol = 1e-8, info = tol)
    }
})

test_that("badly scaled columns (1e-8, 1e8) match", {
    n <- 250; p <- 50
    x <- matrix(rnorm(n * p), n, p)
    x[, 1:10] <- x[, 1:10] * 1e-8
    x[, 30:40] <- x[, 30:40] * 1e8
    for (nb in c(8L, 32L)) expect_bqr_matches(x, nb = nb, info = nb)
    x[, 45] <- x[, 2] * 1e16 # collinear across scales
    for (nb in c(8L, 32L)) expect_bqr_matches(x, nb = nb, rtol = 1e-8, info = nb)
})

test_that("model.matrix factor dummy traps", {
    n <- 400
    d <- data.frame(f = factor(sample(letters[1:5], n, TRUE)),
                    g = factor(sample(LETTERS[1:4], n, TRUE)),
                    z = rnorm(n), w = rnorm(n))
    d$h <- d$f # aliased factor
    d$v <- d$z + d$w
    mm1 <- model.matrix(~ f + g + z + w + v, d)
    mm2 <- model.matrix(~ f * z + h + g, d)
    mm3 <- model.matrix(~ 0 + f + g, d,
                        contrasts.arg = list(g = contrasts(d$g, FALSE))) # full dummies for both: trap
    mm4 <- cbind(model.matrix(~ f:g + z, d), rep(1, n))
    for (mm in list(mm1, mm2, mm3, mm4)) for (nb in c(2L, 8L, 32L)) {
        b <- expect_bqr_matches(mm, nb = nb)
        expect_lt(b$rank, ncol(mm))
    }
})

test_that("colnames are permuted like base and integer input works", {
    x <- matrix(rnorm(60), 20, 3, dimnames = list(NULL, c("a", "b", "c")))
    x[, 1] <- 0
    expect_identical(colnames(bqr(x)$qr), colnames(qr(x)$qr))
    xi <- matrix(sample(1:10, 50, TRUE), 10, 5)
    expect_bqr_matches(xi)
    expect_bqr_matches(data.frame(a = rnorm(10), b = rnorm(10)))
})

test_that("non-finite input errors like base", {
    x <- matrix(c(1, NA, 3, 4, 5, 6), 3)
    expect_error(qr(x))
    expect_error(bqr(x), "NA/NaN/Inf")
    x[2] <- Inf
    expect_error(bqr(x), "NA/NaN/Inf")
})

test_that("results do not depend on block size", {
    x <- matrix(rnorm(400 * 120), 400, 120)
    x[, c(5, 60, 119)] <- x[, c(1, 2, 3)]
    r <- lapply(c(1L, 3L, 16L, 32L, 64L, 200L), function(nb) bqr(x, nb = nb))
    for (i in 2:length(r)) {
        expect_identical(r[[i]]$pivot, r[[1]]$pivot)
        expect_identical(r[[i]]$rank, r[[1]]$rank)
        expect_equal(r[[i]]$qr[, 1:r[[1]]$rank], r[[1]]$qr[, 1:r[[1]]$rank], tolerance = 1e-10)
    }
})

test_that("level-1 panel ablation gives the same decomposition", {
    x <- matrix(rnorm(300 * 90), 300, 90)
    x[, c(10, 40, 41, 88)] <- x[, c(1, 2, 2, 3)] + c(0, 0, 0, 1e-12)
    for (nb in c(8L, 32L)) {
        a <- bqr(x, nb = nb, panel = "level1")
        b <- bqr(x, nb = nb)
        expect_identical(a$pivot, b$pivot)
        expect_identical(a$rank, b$rank)
        expect_equal(a$qr[, 1:a$rank], b$qr[, 1:a$rank], tolerance = 1e-10)
        expect_bqr_matches(x, nb = nb)
    }
})

test_that("randomized fuzz: rank and pivot identical to dqrdc2", {
    set.seed(99)
    for (it in 1:150) {
        n <- sample(c(20, 50, 200), 1); p <- sample(5:min(n, 120), 1)
        x <- matrix(rnorm(n * p), n, p) * rep(10^runif(p, -4, 4), each = n)
        for (d in seq_len(sample(0:min(10, p - 2), 1))) {
            j <- sample(p, 1); s <- sample(setdiff(1:p, j), 2)
            x[, j] <- x[, s[1]] * rnorm(1) + x[, s[2]] * rnorm(1)
        }
        if (runif(1) < 0.3) { # a column within a factor 2 of the tolerance
            j <- sample(p, 1); s <- sample(setdiff(1:p, j), 1)
            e <- 1e-7 * 10^runif(1, -0.3, 0.3)
            x[, j] <- x[, s] + e * sqrt(sum(x[, s]^2)) * rnorm(n) / sqrt(n)
        }
        a <- qr(x)
        for (nb in c(4L, 32L)) {
            b <- bqr(x, nb = nb)
            expect_identical(b$rank, a$rank)
            expect_identical(b$pivot, a$pivot)
        }
    }
})

test_that("tall designs (long-vector panel code paths) match base", {
    # n >= 1e5 so the panel's norms and matrix-vector products take the
    # OpenMP code path in builds with OpenMP
    set.seed(31)
    n <- 120000
    x <- matrix(rnorm(n * 70), n, 70)
    x[, 10] <- x[, 3] + x[, 5]                  # exact collinearity
    x[, 40] <- x[, 2] + 1e-9 * rnorm(n)         # near collinearity
    x[, 55] <- 0                                # zero column
    expect_bqr_matches(x, nb = 32L, info = "tall")
    y <- drop(x[, 1:4] %*% c(1, -1, 2, 0.5)) + rnorm(n)
    expect_equal(bqr_lm_fit(x, y, path = "blocked")$coefficients,
                 .lm.fit(x, y)$coefficients, tolerance = 1e-8)
})

test_that("bqr_qty() and bqr_qy() reject non-finite y like qr.qty()", {
    set.seed(31)
    x <- matrix(rnorm(60 * 5), 60); q <- bqr(x, path = "blocked")
    for (bad in list(NA_real_, NaN, Inf, -Inf)) {
        y <- rnorm(60); y[7] <- bad
        expect_error(qr.qty(q, y))
        expect_error(bqr_qty(q, y), "NA/NaN/Inf in 'y'", fixed = TRUE)
        expect_error(bqr_qy(q, y), "NA/NaN/Inf in 'y'", fixed = TRUE)
        e <- tryCatch(bqr_qty(q, y), error = identity)
        expect_identical(deparse(conditionCall(e)[[1L]]), "bqr_qty")
        # qr.coef() returns NA there, and so does bqr_coef()
        expect_identical(bqr_coef(q, y), qr.coef(q, y))
    }
    expect_error(bqr_qty(q, as.character(rnorm(60))), "NA/NaN/Inf in 'y'", fixed = TRUE)
    expect_equal(bqr_qty(q, rep(TRUE, 60)), qr.qty(q, rep(1, 60)))
})

test_that("a 'qr' object with integer storage works", {
    x <- matrix(c(2L, 0L, 0L, 0L, 3L, 0L, 1L, 1L, 4L, 1L, 2L, 5L), 4)
    q <- qr(x)
    qi <- q
    qi$qr <- matrix(as.integer(round(q$qr)), nrow(q$qr), dimnames = dimnames(q$qr))
    qd <- qi; storage.mode(qd$qr) <- "double"
    y <- matrix(c(1, 2, 3, 4, 5, 6, 7, 8), 4)
    expect_identical(bqr_qty(qi, y), bqr_qty(qd, y))
    expect_identical(bqr_qy(qi, y), bqr_qy(qd, y))
    expect_identical(bqr_coef(qi, y), bqr_coef(qd, y))
})

test_that("bad nb is an error, not a silent coercion", {
    x <- matrix(rnorm(200 * 40), 200)
    y <- rnorm(200)
    q <- bqr(x, path = "blocked")
    for (bad in list(NA, 0, -5, 2.7, Inf, "a", c(8, 16),
                     .Machine$integer.max)) {
        expect_error(bqr(x, nb = bad, path = "blocked"), "'nb'")
        expect_error(bqr_lm_fit(x, y, nb = bad, path = "blocked"), "'nb'")
        expect_error(bqr_qty(q, y, nb = bad), "'nb'")
        expect_error(bqr_qy(q, y, nb = bad), "'nb'")
        expect_error(bqr_coef(q, y, nb = bad), "'nb'")
    }
    # the largest allowed nb still gives the right answer
    expect_equal(bqr_qty(q, y, nb = 4096), qr.qty(qr(x), y))
    expect_equal(bqr_coef(q, y, nb = 4096), qr.coef(qr(x), y))
})

test_that("non-finite tol is an error", {
    x <- matrix(rnorm(200 * 40), 200)
    y <- rnorm(200)
    for (bad in list(NA_real_, NaN, Inf, -Inf, "a", c(1e-7, 1e-6))) {
        expect_error(bqr(x, tol = bad, path = "blocked"), "'tol'")
        expect_error(bqr_lm_fit(x, y, tol = bad, path = "blocked"), "'tol'")
    }
})

test_that("complex input goes to base R regardless of size or path", {
    small <- matrix(complex(real = rnorm(20), imaginary = rnorm(20)), 5)
    big <- matrix(complex(real = rnorm(200 * 70), imaginary = rnorm(200 * 70)), 200)
    expect_equal(bqr(small), qr(small))
    expect_equal(bqr(big, path = "blocked"), qr(big))
})

test_that("malformed qr objects are rejected before reaching C", {
    q <- bqr(matrix(rnorm(400), 40), path = "blocked")
    y <- rnorm(40)
    bad <- q; bad$rank <- 50L
    expect_error(bqr_qty(bad, y), "'rank'")
    bad <- q; bad$rank <- NA_integer_
    expect_error(bqr_coef(bad, y), "'rank'")
    bad <- q; bad$qraux <- bad$qraux[-1]
    expect_error(bqr_qy(bad, y), "'qraux'")
})

test_that("long factorizations can be interrupted (R_CheckUserInterrupt)", {
    skip_on_cran()
    set.seed(3)
    x <- matrix(rnorm(12000 * 1000), 12000)
    x0 <- x[1:5, 1:5]
    # A time limit is enforced only inside R_CheckUserInterrupt(). Without
    # the interrupt checks in the C loops, the call runs to completion and
    # returns normally, so getting the error proves the checks fire.
    # (Wall-clock bounds are not asserted: they vary too much across
    # machines.)
    t_full <- system.time(bqr(x, path = "blocked"))[["elapsed"]]
    setTimeLimit(elapsed = t_full / 10, transient = TRUE)
    on.exit(setTimeLimit(elapsed = Inf), add = TRUE)
    expect_error(bqr(x, path = "blocked"), "time limit")
    setTimeLimit(elapsed = Inf)
    # the caller's matrix is untouched
    expect_identical(x[1:5, 1:5], x0)
})
