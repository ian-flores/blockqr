# Regression tests for the adversarial review findings.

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

test_that("zero diagonal with tol = 0 matches .lm.fit (dqrsl partial solve)", {
    X2 <- cbind(1:6, 0, c(3, 1, 4, 1, 5, 9))
    yy <- c(1, 3, 2, 5, 4, 6)
    a <- .lm.fit(X2, yy, tol = 0)
    b <- bqr_lm_fit(X2, yy, tol = 0, path = "blocked")
    expect_equal(b$coefficients, a$coefficients)
    expect_equal(b$effects, a$effects)
    expect_equal(b$residuals, a$residuals)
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

test_that("fallback thresholds: options are validated, defaults exclude p = 50", {
    expect_false(bqr_use_blocked(1e5, 50))
    expect_true(bqr_use_blocked(1e5, 200, tall_max = Inf))
    expect_true(bqr_use_blocked(1e3, 500))
    expect_error(bqr_use_blocked(1e5, 200, tall_max = NA), "tall_max")
    expect_error(bqr_use_blocked(1e5, 200, tall_max = c(1, 2)), "tall_max")
    expect_error(bqr_use_blocked(1e5, 200, tall_p_min = "a"), "tall_p_min")
    old <- options(blockqr.p_min = "a")
    expect_error(bqr_use_blocked(1e5, 200), "blockqr")
    options(blockqr.p_min = NULL, blockqr.work_min = NA)
    expect_error(bqr_use_blocked(1e5, 200), "blockqr")
    options(old)
    options(blockqr.work_min = NULL)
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
