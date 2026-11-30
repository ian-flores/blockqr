test_that("bqr_use_blocked implements the documented rule", {
    expect_false(bqr_use_blocked(1000, 10))
    expect_false(bqr_use_blocked(1e5, 20))       # p < p_min
    expect_false(bqr_use_blocked(1e5, 50))       # p < p_min (64)
    expect_false(bqr_use_blocked(1e4, 100))      # n p^2 = 1e8 < 2e8
    expect_true(bqr_use_blocked(1e5, 64))
    expect_true(bqr_use_blocked(1e4, 200))
    expect_false(bqr_use_blocked(10, 1e4))       # n < p_min
    expect_true(bqr_use_blocked(1e4, 100, work_min = 1e7))
    old <- options(blockqr.p_min = 5, blockqr.work_min = 1)
    on.exit(options(old))
    expect_true(bqr_use_blocked(10, 5))
})

test_that("path = 'base' and small 'auto' problems return base::qr exactly", {
    x <- matrix(rnorm(200), 40, 5)
    expect_identical(bqr(x, path = "base"), qr(x))
    expect_identical(bqr(x, path = "auto"), qr(x))
    y <- rnorm(40)
    expect_identical(bqr_lm_fit(x, y, path = "base"), .lm.fit(x, y))
    expect_identical(bqr_lm_fit(x, y, path = "auto"), .lm.fit(x, y))
    old <- options(blockqr.path = "base")
    on.exit(options(old))
    expect_identical(bqr(x), qr(x))
    expect_identical(bqr_lm.fit(x, y), lm.fit(x, y))
})

test_that("path = 'blocked' and large 'auto' problems use the blocked code", {
    x <- matrix(rnorm(300 * 40), 300, 40)
    x[, 7] <- x[, 2]
    b <- bqr(x, path = "blocked", panel = "level1")
    b2 <- bqr(x, path = "blocked")
    # the two panel variants differ in rounding, base differs from both:
    # proves that the blocked code ran
    expect_false(identical(b2$qr, qr(x)$qr))
    expect_identical(b2$pivot, qr(x)$pivot)
    old <- options(blockqr.work_min = 1, blockqr.p_min = 32)
    on.exit(options(old))
    b3 <- bqr(x, path = "auto")
    expect_identical(b3, b2)
    expect_error(bqr(x, path = "nope"))
})
