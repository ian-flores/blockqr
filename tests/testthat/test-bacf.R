# bacf() returns the same "acf" object as stats::acf(); values agree to
# rounding (the FFT sums in a different order), everything else exactly.
expect_acf_matches <- function(x, ..., tol = 1e-11, info = "") {
    a <- tryCatch(acf(x, ..., plot = FALSE),
                  error = function(e) structure(conditionMessage(e), class = "err"))
    b <- tryCatch(bacf(x, ..., plot = FALSE, path = "blocked"),
                  error = function(e) structure(conditionMessage(e), class = "err"))
    if (inherits(a, "err")) {
        expect_identical(unclass(b), unclass(a), info = info)
        return(invisible())
    }
    expect_s3_class(b, "acf")
    expect_identical(names(b), names(a), info = info)
    for (nm in setdiff(names(a), "acf"))
        expect_identical(b[[nm]], a[[nm]], info = paste(info, nm))
    expect_identical(dim(b$acf), dim(a$acf), info = info)
    expect_identical(is.na(b$acf), is.na(a$acf), info = info)
    ok <- !is.na(a$acf)
    expect_equal(b$acf[ok], a$acf[ok], tolerance = tol, info = info)
}

test_that("univariate series, all types", {
    set.seed(1)
    x <- arima.sim(list(ar = 0.6), 2000)
    for (ty in c("correlation", "covariance", "partial"))
        for (lm in list(NULL, 0, 5, 300, 1999, 5000))
            expect_acf_matches(x, lag.max = lm, type = ty,
                               info = paste(ty, format(lm)))
    expect_acf_matches(x, lag.max = 100, demean = FALSE)
    expect_acf_matches(as.numeric(x) + 1e6, lag.max = 100)
    expect_acf_matches(ts(rnorm(500), frequency = 12), lag.max = 60)
})

test_that("multivariate series", {
    set.seed(2)
    x <- ts(matrix(rnorm(600 * 3), 600, 3, dimnames = list(NULL, c("a", "b", "c"))),
            frequency = 4)
    x[, 2] <- x[, 2] + 0.5 * x[, 1]
    for (ty in c("correlation", "covariance"))
        expect_acf_matches(x, lag.max = 120, type = ty, info = ty)
    expect_acf_matches(x)
    expect_acf_matches(as.data.frame(x), lag.max = 40)
})

test_that("missing values with na.pass", {
    set.seed(3)
    x <- rnorm(800)
    x[sample(800, 60)] <- NA
    expect_acf_matches(x, lag.max = 200, na.action = na.pass)
    expect_acf_matches(x, lag.max = 200, na.action = na.pass, type = "covariance")
    m <- cbind(x, rev(x))
    expect_acf_matches(m, lag.max = 100, na.action = na.pass)
    y <- c(rnorm(10), rep(NA, 790))                   # lags with no pairs -> NA
    expect_acf_matches(y, lag.max = 400, na.action = na.pass)
    expect_acf_matches(x, lag.max = 10)                # na.fail error
})

test_that("degenerate inputs and errors", {
    expect_acf_matches(5, lag.max = 0)
    expect_acf_matches(c(1, 2), lag.max = 1)
    expect_acf_matches(rep(3, 50), lag.max = 10)       # zero variance
    expect_acf_matches(rnorm(20), lag.max = -1)
    expect_acf_matches(letters)
    expect_acf_matches(1:100, lag.max = 30)
})

test_that("series name, plot and auto path", {
    myseries <- rnorm(300)
    b <- bacf(myseries, lag.max = 50, plot = FALSE, path = "blocked")
    expect_identical(b$series, "myseries")
    pdf(NULL); on.exit(dev.off())
    r <- bacf(myseries, lag.max = 50, path = "blocked")
    expect_s3_class(r, "acf")
    a <- bacf(myseries, lag.max = 5, plot = FALSE, path = "auto")
    expect_identical(a, acf(myseries, lag.max = 5, plot = FALSE))
})

test_that("bacf() hands Inf and overflowing values to acf()", {
    set.seed(1)
    x <- cbind(a = rnorm(500), b = rnorm(500))
    x[10, 1] <- Inf
    for (type in c("covariance", "correlation")) {
        a <- bacf(x, 200, type, plot = FALSE, na.action = na.pass, path = "blocked")
        b <- acf(x, 200, type, plot = FALSE, na.action = na.pass)
        expect_identical(a$acf, b$acf, info = type)
    }
    x[10, 1] <- -Inf
    expect_identical(bacf(x, 200, "covariance", plot = FALSE, path = "blocked")$acf,
                     acf(x, 200, "covariance", plot = FALSE)$acf)
    y <- rnorm(500) * 1e160
    expect_identical(bacf(y, 150, "covariance", plot = FALSE, path = "blocked")$acf,
                     acf(y, 150, "covariance", plot = FALSE)$acf)
    # finite data that does not overflow still uses the FFT
    with_opt(list(blockqr.verbose = TRUE, blockqr.path = "auto"),
             expect_message(bacf(rnorm(500) * 1e100, 150, plot = FALSE),
                            "FFT"))
})
