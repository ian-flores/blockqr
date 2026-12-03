uses <- c("everything", "all.obs", "complete.obs", "na.or.complete",
          "pairwise.complete.obs")

# Compare one call of f (cor/cov/var) and its b-version on the same args:
# value (with NA pattern), dimnames, and the set of warnings / the error.
expect_same_as_base <- function(f, bf, ..., tol = 1e-12, info = "",
                                check_warnings = TRUE) {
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
    if (check_warnings) expect_identical(b$w, a$w, info = info)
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

check_kendall <- function(x, y = NULL, info = "") {
    for (u in uses) {
        # base R's Kendall with use = "everything" and no y reads an
        # uninitialized scale for columns containing NA, so whether it warns
        # "the standard deviation is zero" there is not reproducible
        cw <- !(u == "everything" && is.null(y) && anyNA(x))
        expect_same_as_base(cor, bcor, x, y, use = u, method = "kendall",
                            tol = 0, info = paste("cor kendall", info, u),
                            check_warnings = cw)
        expect_same_as_base(cov, bcov, x, y, use = u, method = "kendall",
                            tol = 0, info = paste("cov kendall", info, u))
    }
}

test_that("Kendall matches base exactly", {
    set.seed(11)
    x <- matrix(rnorm(120 * 6), 120, 6, dimnames = list(NULL, letters[1:6]))
    y <- matrix(rnorm(120 * 3), 120, 3)
    check_kendall(x, info = "x")
    check_kendall(x, y, info = "x,y")
    check_kendall(x[, 1], y, info = "vec,y")
    check_kendall(x[, 1], y[, 2], info = "vec,vec")
    ties <- matrix(sample(1:4, 150 * 5, TRUE), 150, 5)    # heavy ties
    ties[, 5] <- 3                                       # constant column
    check_kendall(ties, info = "ties")
    check_kendall(ties, ties[, 1:2] * -1, info = "ties xy")
    xi <- x; xi[3, 2] <- Inf; xi[4, 2] <- Inf; xi[5, 3] <- -Inf
    check_kendall(xi, info = "inf")
})

test_that("Kendall with missing values, tiny n and degenerate input", {
    set.seed(12)
    x <- matrix(sample(1:6, 80 * 5, TRUE) + 0, 80, 5)
    x[sample(400, 40)] <- NA
    x[, 4] <- NA
    x[1:40, 5] <- NA
    y <- matrix(rnorm(80 * 2), 80, 2); y[sample(160, 10)] <- NA
    check_kendall(x, info = "na")
    check_kendall(x, y, info = "na xy")
    check_kendall(x[1:2, ], info = "n=2")
    check_kendall(x[1, , drop = FALSE], info = "n=1")
    check_kendall(matrix(c(1, 1, 1, 2, 3, 4), 3), info = "const col")
    check_kendall(matrix(runif(40) > 0.5, 20), info = "logical")
})

test_that("Kendall random shapes", {
    set.seed(13)
    for (it in 1:15) {
        n <- sample(c(3:8, 50, 300), 1); p <- sample(1:6, 1)
        x <- matrix(round(rnorm(n * p), sample(0:2, 1)), n, p)
        x[runif(n * p) < runif(1, 0, 0.3)] <- NA
        check_kendall(x, info = paste("it", it))
    }
})

test_that("pairwise Spearman matches base", {
    set.seed(21)
    sp <- function(x, y = NULL, info = "")
        expect_same_as_base(cor, bcor, x, y, use = "pairwise.complete.obs",
                            method = "spearman", info = info)
    x <- matrix(round(rnorm(200 * 7), 1), 200, 7, dimnames = list(NULL, LETTERS[1:7]))
    x[sample(1400, 150)] <- NA
    sp(x, info = "x")
    sp(x, x[, 1:3] * 2 + 1, info = "x,y")
    sp(x[, 1], x[, 2], info = "vec,vec")
    sp(x[, 1], x, info = "vec,mat")
    t <- matrix(sample(1:3, 60 * 4, TRUE) + 0, 60, 4)    # heavy ties
    t[1:30, 1] <- NA; t[31:60, 2] <- NA                  # cols 1, 2 share no row
    t[, 4] <- 2                                          # constant -> warnings
    sp(t, info = "ties")
    sp(t[1:2, ], info = "n=2")
    sp(matrix(c(NA, 1, NA, 2), 2), info = "one shared row")
    expect_same_as_base(cor, bcor, matrix(numeric(0), 0, 3),
                        use = "pairwise.complete.obs", method = "spearman")
    expect_same_as_base(cor, bcor, numeric(0), 1:3,
                        use = "pairwise.complete.obs", method = "spearman")
    for (it in 1:10) {
        n <- sample(c(3:6, 40, 300), 1); p <- sample(1:6, 1)
        r <- matrix(round(rnorm(n * p), sample(0:2, 1)), n, p)
        r[runif(n * p) < runif(1, 0, 0.4)] <- NA
        sp(r, info = paste("it", it))
    }
})

test_that("rank-based pairwise corner cases behave like base (incl. its errors)", {
    one <- matrix(c(NA, 1), 2, 1)          # base: diag(diag(NA)) fails
    for (m in c("spearman", "kendall")) {
        expect_same_as_base(cor, bcor, one, use = "pairwise.complete.obs",
                            method = m, info = m)
        expect_same_as_base(cor, bcor, matrix(1:4 + 0, 4, 1),
                            use = "pairwise.complete.obs", method = m, info = m)
        expect_same_as_base(cor, bcor, matrix(numeric(0), 0, 2),
                            use = "pairwise.complete.obs", method = m, info = m)
    }
})

test_that("errors and warnings name the function the user called", {
    e <- tryCatch(bcor(matrix(numeric(), 0, 2)[, FALSE], use = "pairwise", method = "kendall",
                       path = "blocked"), error = identity)
    expect_identical(conditionCall(e)[[1L]], quote(bcor))
    w <- tryCatch(bcor(cbind(1:3, c(1, 1, 1)), path = "blocked"), warning = identity)
    expect_identical(conditionMessage(w), "the standard deviation is zero")
    expect_identical(conditionCall(w)[[1L]], quote(bcor))
    w <- tryCatch(bcov(cbind(1:3, c(1, 1, 1)), method = "kendall", path = "blocked"),
                  warning = identity, error = identity)
    expect_false(inherits(w, "condition") && identical(conditionCall(w)[[1L]], quote(.bcorcov)))
    e <- tryCatch(bvar(matrix(NA_real_, 3, 2), use = "all.obs", path = "blocked"),
                  error = identity)
    expect_identical(conditionCall(e)[[1L]], quote(bvar))
})

test_that("zero-variance warnings follow base R's pair loop exactly", {
    # base warns for a constant column without NA when any column comes
    # before it (even one with NA), or a column without NA comes after it
    k <- c(2, 2, 2)
    cases <- list(cbind(NA_real_, k), cbind(c(1, NA, 3), k), cbind(k, c(1, NA, 3)),
                  cbind(k, c(1, 2, 3)), cbind(k), cbind(k, k), cbind(c(NA, 1, 2), NA, k),
                  cbind(k, NA, NA), cbind(1:3, k, NA), cbind(c(1e8, NA), c(2e8, 2e8)))
    for (i in seq_along(cases))
        for (m in c("pearson", "spearman"))
            expect_same_as_base(cor, bcor, cases[[i]], use = "everything", method = m,
                                info = paste("case", i, m))
})
