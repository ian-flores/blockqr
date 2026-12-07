methods <- c("euclidean", "maximum", "manhattan", "canberra", "binary",
             "minkowski")

# Same value, NA/NaN pattern and attributes (other than call) as stats::dist.
expect_dist_matches <- function(x, method, ..., tol = 1e-12, info = "",
                                threads = 2L) {
    run <- function(g) {
        w <- character()
        v <- withCallingHandlers(
            tryCatch(g(), error = function(e) structure(conditionMessage(e), class = "err")),
            warning = function(w_) { w <<- c(w, conditionMessage(w_)); invokeRestart("muffleWarning") })
        list(v = v, w = w)
    }
    a <- run(function() dist(x, method = method, ...))
    # restore the caller's setting, not the loop's first one
    old <- options(blockqr.dist_gram_min = NULL); on.exit(options(old))
    for (gm in c(0, Inf)) {
        options(blockqr.dist_gram_min = gm)
        i <- paste(info, method, "gram_min", gm)
        b <- run(function() bdist(x, method = method, ..., threads = threads,
                                  path = "blocked"))
        if (inherits(a$v, "err")) {
            expect_identical(unclass(b$v), unclass(a$v), info = i)
            next
        }
        expect_identical(b$w, a$w, info = i)
        at <- attributes(a$v); bt <- attributes(b$v)
        at$call <- bt$call <- NULL
        expect_identical(bt, at, info = i)
        expect_identical(is.na(b$v), is.na(a$v), info = i)
        expect_identical(is.nan(b$v), is.nan(a$v), info = i)
        ok <- !is.na(a$v)
        expect_equal(as.numeric(b$v)[ok], as.numeric(a$v)[ok], tolerance = tol,
                     info = i)
    }
}

check_methods <- function(x, info = "", ...) {
    for (m in methods) expect_dist_matches(x, m, ..., info = info)
    expect_dist_matches(x, "minkowski", p = 0.5, info = info)
    expect_dist_matches(x, "minkowski", p = 3, info = info)
}

test_that("matches dist on clean data, several shapes", {
    set.seed(1)
    for (sh in list(c(50, 1), c(50, 3), c(100, 17), c(200, 40), c(700, 30),
                    c(2, 5), c(1, 4), c(0, 3))) {
        x <- matrix(rnorm(prod(sh)), sh[1], sh[2])
        check_methods(x, info = paste(sh, collapse = "x"))
    }
    xb <- matrix(rbinom(300 * 20, 1, 0.3), 300, 20)
    check_methods(xb, info = "binary data")
    check_methods(matrix(numeric(0), 5, 0), info = "nc=0")
})

test_that("matches dist with NA, NaN and Inf", {
    set.seed(2)
    x <- matrix(rnorm(150 * 20), 150, 20)
    x[sample(length(x), 200)] <- NA
    x[5, 3] <- NaN
    x[7, ] <- NA                    # an all-missing observation
    check_methods(x, info = "na")
    xi <- matrix(rnorm(80 * 20), 80, 20)
    xi[3, 4] <- Inf; xi[9, 4] <- Inf; xi[11, 2] <- -Inf
    for (m in methods[-5]) expect_dist_matches(xi, m, info = "inf")
    expect_dist_matches(xi, "binary", info = "inf binary")   # via stats
    xz <- matrix(0, 30, 20); xz[1:3, 1] <- 1
    check_methods(xz, info = "zeros")   # canberra 0/0, binary count 0
})

test_that("attributes, labels, diag/upper, data frames, integer, logical", {
    set.seed(3)
    x <- matrix(rnorm(60 * 20), 60, 20, dimnames = list(paste0("r", 1:60), NULL))
    expect_dist_matches(x, "euclidean", diag = TRUE, upper = TRUE)
    expect_dist_matches(x, "minkowski", p = 1.5, diag = TRUE)
    expect_dist_matches(as.data.frame(x), "manhattan")
    expect_dist_matches(matrix(sample(-5:5, 600, TRUE), 30), "euclidean")
    expect_dist_matches(matrix(runif(600) > 0.5, 30), "binary")
    expect_dist_matches(x, "eucl")
    expect_dist_matches(x, "euclidian")
    expect_dist_matches(x, "minkowski", p = -1)
    expect_dist_matches(x, "minkowski", p = Inf)
    expect_error(bdist(x, "foo"), "invalid distance method")
    expect_dist_matches(x, "m")
    expect_error(bdist(x, threads = 0, path = "blocked"), "threads")
    d <- bdist(x, path = "blocked")
    expect_identical(attr(d, "call"), quote(bdist(x = x, path = "blocked")))
    expect_identical(dimnames(as.matrix(d)), dimnames(as.matrix(dist(x))))
    expect_equal(as.matrix(d), as.matrix(dist(x)), tolerance = 1e-13)
})

test_that("euclidean stays accurate on hostile data", {
    set.seed(4)
    x <- matrix(rnorm(400 * 50), 400, 50)
    near <- x; near[2:400, ] <- rep(x[1, ], each = 399) + 1e-7 * x[2:400, ]
    near <- near + 1e3
    expect_dist_matches(near, "euclidean", tol = 1e-10, info = "near-dup")
    cl <- x * 1e-4 + rep(c(0, 1e4), each = 200)    # two tight distant clusters
    expect_dist_matches(cl, "euclidean", tol = 1e-10, info = "clusters")
    big <- x * 1e150; small <- x * 1e-150
    expect_dist_matches(big, "euclidean", tol = 1e-10, info = "big")
    expect_dist_matches(small, "euclidean", tol = 1e-10, info = "small")
    dup <- x[c(1:200, 1:200), ]                     # exact duplicates -> 0
    d <- bdist(dup, path = "blocked", threads = 2)
    expect_true(all(as.matrix(d)[cbind(1:200, 201:400)] == 0))
})

test_that("threads and tile boundaries give identical results", {
    set.seed(5)
    x <- matrix(rnorm(1100 * 20), 1100, 20)       # > one 512-row Gram tile
    # for a given path: the default cutoff depends on the thread count, so
    # fix it (0: Gram path for euclidean, Inf: direct kernel)
    for (gm in c(0, Inf)) for (m in c("euclidean", "manhattan")) {
        with_opt(list(blockqr.dist_gram_min = gm), {
            d1 <- bdist(x, m, threads = 1, path = "blocked")
            d2 <- bdist(x, m, threads = 2, path = "blocked")
        })
        expect_identical(as.numeric(d1), as.numeric(d2), info = paste(m, gm))
        expect_equal(as.numeric(d1), as.numeric(dist(x, m)), tolerance = 1e-12)
    }
})

test_that("path dispatch", {
    x <- matrix(rnorm(40), 10)
    d <- bdist(x, path = "auto")                  # tiny: auto -> stats
    expect_identical(as.numeric(d), as.numeric(dist(x)))
    expect_identical(attr(d, "call"), quote(bdist(x = x, path = "auto")))
    old <- options(blockqr.dist_work_min = 0); on.exit(options(old))
    expect_identical(attr(bdist(x, path = "auto"), "method"), "euclidean")
    expect_identical(as.numeric(bdist(x, path = "base")), as.numeric(dist(x)))
})

test_that("binary distance is exact across word boundaries and NA masks", {
    set.seed(6)
    for (nc in c(1, 63, 64, 65, 130)) {
        x <- matrix(rbinom(120 * nc, 1, 0.2) * rnorm(120 * nc), 120, nc)
        x[sample(length(x), length(x) %/% 10)] <- NA
        x[5, ] <- 0                                  # all-zero row
        x[9, ] <- NA                                 # all-missing row
        a <- dist(x, "binary")
        b <- bdist(x, "binary", threads = 2, path = "blocked")
        expect_identical(as.numeric(b), as.numeric(a), info = paste("nc", nc))
    }
})

test_that("euclidean with missing values matches dist on hostile data", {
    set.seed(7)
    x <- matrix(rnorm(300 * 40), 300, 40)
    x[sample(length(x), 600)] <- NA
    expect_dist_matches(x, "euclidean", info = "random NA")
    near <- x
    near[2:300, ] <- rep(x[1, ], each = 299) + 1e-7 * x[2:300, ]
    near <- near + 1e3                       # near-duplicates far from 0
    near[sample(length(near), 300)] <- NA
    expect_dist_matches(near, "euclidean", tol = 1e-10, info = "near-dup NA")
    nov <- x
    nov[1:150, 1:20] <- NA; nov[151:300, 21:40] <- NA   # halves share no column
    nov[5, ] <- NA                                       # all-missing row
    expect_dist_matches(nov, "euclidean", info = "no overlap")
    nc <- x; nc[, 3] <- NA; nc[, 7] <- NaN               # missing columns
    expect_dist_matches(nc, "euclidean", info = "NA columns")
    big <- x * 1e150; big[1:10, 1] <- 1e300              # huge values with NA
    expect_dist_matches(big, "euclidean", tol = 1e-10, info = "huge")
    xi <- x; xi[3, 4] <- Inf                             # Inf with NA
    expect_dist_matches(xi, "euclidean", info = "Inf and NA")
    tall <- matrix(rnorm(1100 * 20), 1100, 20)            # > one Gram tile
    tall[sample(length(tall), 500)] <- NA
    expect_dist_matches(tall, "euclidean", info = "tiles")
})

test_that("direct kernels give base R's bits, so ties stay ties", {
    # rounding differences break exact ties, which change ranks and
    # hclust() merge orders; the direct kernels sum in base R's order
    set.seed(41)
    x <- matrix(round(runif(203 * 37) * 10) / 10, 203)
    for (m in c("euclidean", "manhattan", "maximum", "canberra", "minkowski"))
        for (t in unique(c(1L, max(test_thread_counts[test_thread_counts <= 3L])))) {
            a <- dist(x, m, p = 3)
            b <- with_opt(list(blockqr.dist_gram_min = Inf),
                          bdist(x, m, p = 3, threads = t, path = "blocked"))
            expect_identical(as.numeric(b), as.numeric(a), info = paste(m, t))
        }
})

test_that("Gram path cutoff: defaults and option", {
    gd <- blockqr:::.dist_gram_default
    expect_identical(gd(1L), 10)                   # single thread: from 10
    d <- gd(16L)
    expect_length(d, 1L)
    expect_true(d %in% c(10, 300, 1000))
    if (!.Call(blockqr:::C_has_openmp)) expect_identical(d, 10)
    # so narrow data get dist()'s exact bits by default
    x2 <- matrix(rnorm(400 * 2), 400)
    expect_identical(as.numeric(bdist(x2, threads = 1, path = "blocked")),
                     as.numeric(dist(x2)))
    # the option overrides the default either way, results agree with dist()
    x <- matrix(rnorm(300 * 12), 300)
    ref <- as.numeric(dist(x))
    for (g in c(2, 12, 13, Inf))
        with_opt(list(blockqr.dist_gram_min = g),
                 expect_equal(as.numeric(bdist(x, threads = 2, path = "blocked")),
                              ref, tolerance = 1e-12))
    # the direct kernel gives dist()'s exact bits; Gram only rounding error
    with_opt(list(blockqr.dist_gram_min = Inf),
             expect_identical(as.numeric(bdist(x, threads = 2, path = "blocked")), ref))
})
