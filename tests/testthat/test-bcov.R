uses <- c("everything", "all.obs", "complete.obs", "na.or.complete",
          "pairwise.complete.obs")

# Compare one call of f (cor/cov/var) and its b-version on the same args:
# value (with NA pattern), dimnames, and the set of warnings / the error.
expect_same_as_base <- function(f, bf, ..., tol = 1e-12, info = "") {
    run <- function(g) {
        w <- character()
        v <- withCallingHandlers(
            tryCatch(g(...), error = function(e) structure(conditionMessage(e), class = "err")),
            warning = function(w_) {
                w <<- c(w, conditionMessage(w_))
                invokeRestart("muffleWarning")
            })
        list(v = v, w = w)
    }
    a <- run(f)
    b <- run(function(...) bf(..., path = "blocked"))
    if (inherits(a$v, "err")) {
        expect_true(inherits(b$v, "err"), info = info)
        expect_identical(unclass(b$v), unclass(a$v), info = info)
        return(invisible())
    }
    expect_false(inherits(b$v, "err"), info = paste(info, unclass(b$v)))
    expect_identical(b$w, a$w, info = info)
    expect_identical(attributes(b$v), attributes(a$v), info = info)
    expect_identical(is.na(b$v), is.na(a$v), info = info)
    expect_identical(is.nan(b$v), is.nan(a$v), info = info)
    ok <- !is.na(a$v)
    expect_equal(b$v[ok], a$v[ok], tolerance = tol, info = info)
}

check_all <- function(x, y = NULL, info = "", tol = 1e-12) {
    for (u in uses) {
        for (m in c("pearson", "spearman")) {
            i <- paste(info, u, m)
            expect_same_as_base(cor, bcor, x, y, use = u, method = m,
                                tol = tol, info = paste("cor", i))
            expect_same_as_base(cov, bcov, x, y, use = u, method = m,
                                tol = tol, info = paste("cov", i))
        }
        expect_same_as_base(var, bvar, x, y, use = u, tol = tol,
                            info = paste("var", info, u))
    }
}

test_that("matches base on clean data", {
    set.seed(1)
    x <- matrix(rnorm(300 * 12), 300, 12, dimnames = list(NULL, letters[1:12]))
    y <- matrix(rnorm(300 * 5), 300, 5)
    check_all(x, info = "x")
    check_all(x, y, info = "x,y")
    check_all(x[, 1], y, info = "vec,y")
    check_all(x, y[, 1], info = "x,vec")
    check_all(x[, 1], y[, 2], info = "vec,vec")
})

test_that("matches base with missing values, NaN and Inf", {
    set.seed(2)
    x <- matrix(rnorm(200 * 8), 200, 8)
    y <- matrix(rnorm(200 * 4), 200, 4, dimnames = list(NULL, LETTERS[1:4]))
    x[sample(length(x), 60)] <- NA
    y[sample(length(y), 20)] <- NA
    x[3, 2] <- NaN
    check_all(x, info = "na x")
    check_all(x, y, info = "na x,y")
    x[, 5] <- NA                     # a column with nothing observed
    check_all(x, info = "all-na col")
    xi <- matrix(rnorm(50 * 4), 50, 4)
    xi[7, 2] <- Inf
    check_all(xi, info = "inf")
})

test_that("matches base for constant columns, tiny n and empty input", {
    set.seed(3)
    x <- matrix(rnorm(40 * 5), 40, 5)
    x[, 3] <- 7
    check_all(x, info = "const")
    x[1:20, 4] <- NA; x[21:40, 2] <- NA      # pairs with no overlap
    check_all(x, info = "no overlap")
    check_all(x[1, , drop = FALSE], info = "n=1")
    check_all(x[0, , drop = FALSE], info = "n=0")
    check_all(matrix(numeric(0), 10, 0), info = "p=0")
    check_all(matrix(c(1, NA, 3, 4, 5, NA), 3), info = "2 cols")
    xl <- matrix(rnorm(60) > 0, 20, 3)
    check_all(xl, info = "logical")
    xint <- matrix(sample(1:5, 60, TRUE), 20, 3)
    check_all(xint, info = "integer")
    check_all(data.frame(a = rnorm(20), b = rnorm(20)), info = "df")
})

test_that("errors match base", {
    x <- matrix(rnorm(20), 10)
    expect_same_as_base(cor, bcor, x, use = "foo")
    expect_same_as_base(cor, bcor, 1:10)
    expect_same_as_base(cor, bcor, x, rnorm(9))
    expect_same_as_base(cor, bcor, letters[1:10], 1:10)
    expect_same_as_base(cov, bcov, x, use = "pairwise", method = "spearman")
    expect_same_as_base(cor, bcor, x, method = "kendall")
    expect_same_as_base(var, bvar, factor(1:3))
    xn <- x; xn[1, 1] <- NA
    expect_same_as_base(cor, bcor, xn, use = "all.obs")
    xn[, 2] <- NA; xn[1, 1] <- 1; xn[2, 1] <- NA
    expect_same_as_base(cor, bcor, xn, use = "complete.obs")
})

test_that("pairwise stays accurate on ill-conditioned data", {
    set.seed(4)
    n <- 500
    x <- matrix(rnorm(n * 6), n, 6)
    x[, 1] <- x[, 1] + 1e8                    # large offset
    x[, 2] <- c(rnorm(n / 2, 1e6), rnorm(n / 2))   # bimodal ...
    x[1:(n / 2), 3] <- NA                     # ... where pairs see one mode
    x[sample(n * 6, 200)] <- NA
    x[, 4] <- x[, 4] * 1e-150                 # tiny scale
    x[, 5] <- x[, 5] * 1e150                  # huge scale
    for (u in c("pairwise.complete.obs", "everything", "complete.obs")) {
        expect_same_as_base(cor, bcor, x, use = u, tol = 1e-10, info = u)
        expect_same_as_base(cov, bcov, x, use = u, tol = 1e-10, info = u)
    }
})

test_that("random NA patterns over many shapes", {
    set.seed(5)
    for (it in 1:30) {
        n <- sample(c(2:6, 30, 200), 1); p <- sample(1:15, 1)
        q <- sample(1:6, 1)
        x <- matrix(rnorm(n * p, sample(c(0, 1e4), 1)), n, p)
        y <- matrix(rnorm(n * q), n, q)
        x[runif(n * p) < runif(1, 0, 0.4)] <- NA
        y[runif(n * q) < 0.1] <- NA
        check_all(x, info = paste("it", it))
        check_all(x, y, info = paste("it xy", it))
    }
})

test_that("path = 'auto' and 'base' dispatch", {
    x <- matrix(rnorm(100), 20)
    expect_identical(bcor(x, path = "base"), cor(x))
    expect_identical(bcor(x, path = "auto"), cor(x))  # tiny: falls back
    old <- options(blockqr.cov_work_min = 0)
    on.exit(options(old))
    expect_equal(bcor(x, path = "auto"), cor(x), tolerance = 1e-14)
    expect_error(bcor(x, path = "nope"))
})
