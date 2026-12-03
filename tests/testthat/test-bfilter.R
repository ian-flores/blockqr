# bfilter() returns the same "ts" object as stats::filter(); convolution
# values agree to rounding, NA positions and attributes exactly.
expect_filter_matches <- function(x, f, ..., tol = 1e-13, info = "") {
    a <- tryCatch(stats::filter(x, f, ...),
                  error = function(e) structure(conditionMessage(e), class = "err"))
    b <- tryCatch(bfilter(x, f, ..., threads = 2L, path = "blocked"),
                  error = function(e) structure(conditionMessage(e), class = "err"))
    if (inherits(a, "err")) {
        expect_identical(unclass(b), unclass(a), info = info)
        return(invisible())
    }
    expect_identical(attributes(b), attributes(a), info = info)
    expect_identical(is.na(b), is.na(a), info = info)
    expect_identical(is.nan(b), is.nan(a), info = info)
    ok <- !is.na(a)
    expect_equal(as.numeric(b)[ok], as.numeric(a)[ok], tolerance = tol, info = info)
}

test_that("convolution filters, both sides, circular or not", {
    set.seed(1)
    x <- rnorm(3000)
    for (nf in c(1, 2, 7, 8, 51, 500, 3000))
        for (sides in 1:2) for (circ in c(FALSE, TRUE)) {
            f <- runif(nf)
            expect_filter_matches(x, f, sides = sides, circular = circ,
                                  info = paste(nf, sides, circ))
        }
    expect_filter_matches(ts(x, start = c(2000, 3), frequency = 12), rep(1 / 13, 13))
})

test_that("missing values and non-finite values", {
    set.seed(2)
    x <- rnorm(1000)
    x[c(5, 6, 400, 999)] <- NA
    x[600] <- NaN
    for (circ in c(FALSE, TRUE)) for (sides in 1:2)
        expect_filter_matches(x, rep(0.1, 10), sides = sides, circular = circ)
    xi <- rnorm(200); xi[50] <- Inf; xi[120] <- -Inf
    expect_filter_matches(xi, c(0.5, 0.5))
    expect_filter_matches(xi, c(1, -1, 1), circular = TRUE)
})

test_that("multivariate series, integer input, recursive method", {
    set.seed(3)
    m <- ts(matrix(rnorm(900), 300, 3, dimnames = list(NULL, c("a", "b", "c"))))
    expect_filter_matches(m, rep(1 / 5, 5))
    expect_filter_matches(1:100, c(1, 2, 1))
    expect_filter_matches(rnorm(100), c(0.5, -0.2), method = "recursive")
    expect_filter_matches(m, 0.3, method = "recursive", init = 1:3)
})

test_that("accuracy with spikes (where an FFT would fail)", {
    set.seed(4)
    x <- rnorm(5000)
    x[2500] <- 1e12
    expect_filter_matches(x, runif(301), tol = 1e-13)
})

test_that("errors match stats::filter", {
    expect_filter_matches(1:5, 1:6)
    expect_filter_matches(1:10, c(1, NA))
    expect_filter_matches(1:10, 1:3, sides = 3)
    expect_filter_matches(1:10, 1:3, circular = NA)
})

test_that("auto path", {
    x <- rnorm(100)
    expect_identical(bfilter(x, 1:3, path = "auto"), stats::filter(x, 1:3))
})

test_that("auto path keeps very short filters in stats", {
    x <- rnorm(1e5)
    expect_identical(bfilter(x, c(0.25, 0.5, 0.25), path = "auto"),
                     stats::filter(x, c(0.25, 0.5, 0.25)))
})
