set.seed(42)

# lm.fit-style post-processing of an .lm.fit-like result (mirrors the
# relevant part of stats::lm.fit)
lmfit_coef <- function(z, x) {
    coef <- z$coefficients
    p <- ncol(x)
    r2 <- if (z$rank < p) (z$rank + 1L):p else integer()
    if (is.matrix(coef)) {
        coef[r2, ] <- NA
        coef[z$pivot, ] <- coef
        rownames(coef) <- colnames(x)
    } else {
        coef[r2] <- NA
        coef[z$pivot] <- coef
        names(coef) <- colnames(x)
    }
    coef
}

compare_lmfit <- function(x, y, tol = 1e-7, nb = 32L, rtol = 1e-10) {
    a <- .lm.fit(x, y, tol = tol)
    b <- bqr_lm_fit(x, y, tol = tol, nb = nb)
    expect_identical(names(b), names(a))
    expect_identical(b$rank, a$rank)
    expect_identical(b$pivot, a$pivot)
    expect_identical(b$pivoted, a$pivoted)
    k <- a$rank
    expect_equal(b$coefficients, a$coefficients, tolerance = rtol)
    expect_equal(b$residuals, a$residuals, tolerance = rtol)
    expect_equal(b$effects, a$effects, tolerance = rtol)
    expect_equal(b$qraux[seq_len(k)], a$qraux[seq_len(k)], tolerance = rtol)
    expect_equal(b$qr[, seq_len(k)], a$qr[, seq_len(k)], tolerance = rtol)
    ref <- stats::lm.fit(x, y, tol = tol)
    expect_equal(unname(lmfit_coef(b, x)), unname(ref$coefficients), tolerance = rtol)
    expect_identical(unname(is.na(lmfit_coef(b, x))), unname(is.na(ref$coefficients)))
    invisible(b)
}

test_that("bqr_lm_fit matches .lm.fit / lm.fit on mtcars with aliasing", {
    d <- mtcars
    d$cyl <- factor(d$cyl)
    d$hp2 <- 2 * d$hp - d$wt        # exact linear combination
    d$cyl2 <- d$cyl                  # aliased factor
    x <- model.matrix(mpg ~ cyl + hp + wt + hp2 + cyl2 + qsec, d)
    b <- compare_lmfit(x, d$mpg)
    co <- lmfit_coef(b, x)
    expect_true(all(is.na(co[c("hp2", "cyl26", "cyl28")])))
    # same as coef(lm())
    fit <- lm(mpg ~ cyl + hp + wt + hp2 + cyl2 + qsec, d)
    expect_equal(co, coef(fit), tolerance = 1e-10)
    for (nb in c(1L, 2L, 4L)) compare_lmfit(x, d$mpg, nb = nb)
})

test_that("bqr_lm_fit matches on larger random designs, single and multi y", {
    for (d in list(c(500, 20), c(2000, 150), c(300, 99))) {
        x <- matrix(rnorm(d[1] * d[2]), d[1], d[2])
        y <- x %*% rnorm(d[2]) + rnorm(d[1])
        compare_lmfit(x, drop(y))
        Y <- cbind(drop(y), rnorm(d[1]), rnorm(d[1]))
        compare_lmfit(x, Y, nb = 16L)
        x[, c(3, d[2])] <- x[, c(1, 2)]
        compare_lmfit(x, drop(y))
    }
})

test_that("bqr_lm_fit edge cases: rank 0, n = 1, NA input", {
    x <- matrix(0, 10, 3); y <- rnorm(10)
    compare_lmfit(x, y)
    compare_lmfit(matrix(2, 1, 1), 3)
    compare_lmfit(matrix(rnorm(3), 1, 3), 3)
    x <- matrix(rnorm(20), 10, 2); x[3] <- NA
    expect_error(bqr_lm_fit(x, y), "NA/NaN/Inf in 'x'")
    x[3] <- 1; y[2] <- NaN
    expect_error(bqr_lm_fit(x, y), "NA/NaN/Inf in 'y'")
})

test_that("glm-style weighted refits agree (IRLS inner step)", {
    n <- 1000; p <- 40
    x <- cbind(1, matrix(rnorm(n * (p - 1)), n))
    x[, 10] <- x[, 2] + x[, 3]
    w <- runif(n, 0.1, 2)
    z <- rnorm(n)
    compare_lmfit(x * sqrt(w), z * sqrt(w))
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
