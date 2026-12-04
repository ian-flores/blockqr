# Results must not depend on the number of threads: every threaded kernel
# gives each output to exactly one thread and sums it in a fixed order,
# so 1, 2, 3 and 8 threads must agree bit for bit. On CRAN, which allows at
# most two cores, only 1 and 2 are tried.

thread_counts <- test_thread_counts

same_for_all_threads <- function(f, info) {
    ref <- NULL
    for (t in thread_counts) {
        v <- with_opt(list(blockqr.threads = t), f(t))
        if (is.null(ref)) ref <- v
        else expect_identical(v, ref, info = paste(info, "threads", t))
    }
}

test_that("the blockqr.threads option reaches every threaded function", {
    with_opt(list(blockqr.threads = 3L),
                        expect_identical(blockqr:::.threads(), 3L))
    with_opt(list(blockqr.threads = NULL),
                        expect_identical(blockqr:::.threads(),
                                         blockqr:::.default_threads()))
    with_opt(list(blockqr.threads = 0L),
                        expect_error(blockqr:::.threads(), "threads"))
    with_opt(list(blockqr.threads = "a"),
                        expect_error(blockqr:::.threads(), "threads"))
})

test_that("bdist() is identical for any number of threads", {
    set.seed(11)
    x <- matrix(rnorm(301 * 23), 301)
    xna <- x; xna[sample(length(x), 300)] <- NA
    xb <- matrix(rbinom(301 * 150, 1, 0.3), 301)
    for (m in c("euclidean", "manhattan", "maximum", "canberra", "minkowski"))
        for (gram in c(2, 1e9)) {
            same_for_all_threads(function(t) with_opt(
                list(blockqr.dist_gram_min = gram),
                bdist(x, m, threads = t, p = 3, path = "blocked")),
                paste(m, gram))
            same_for_all_threads(function(t) with_opt(
                list(blockqr.dist_gram_min = gram),
                bdist(xna, m, threads = t, p = 3, path = "blocked")),
                paste(m, gram, "NA"))
        }
    same_for_all_threads(function(t) bdist(xb, "binary", threads = t,
                                           path = "blocked"), "binary")
})

test_that("bfilter() is identical for any number of threads", {
    set.seed(12)
    z <- rnorm(20011); z[sample(20011, 40)] <- NA
    for (k in c(1, 7, 64, 301)) {
        fk <- rnorm(k)
        for (sides in 1:2)
            for (circ in c(FALSE, TRUE))
                same_for_all_threads(function(t) bfilter(
                    z, fk, sides = sides, circular = circ,
                    threads = t, path = "blocked"),
                    paste(k, sides, circ))
    }
})

test_that("rank correlations are identical for any number of threads", {
    set.seed(13)
    x <- matrix(sample(40, 400 * 9, TRUE), 400)
    x[sample(length(x), 100)] <- NA
    for (u in c("everything", "complete.obs", "pairwise.complete.obs"))
        for (m in c("kendall", "spearman"))
            same_for_all_threads(function(t) bcor(x, use = u, method = m,
                                                  path = "blocked"),
                                 paste(u, m))
})

test_that("bcor() follows the blockqr.threads option", {
    # 1 thread and 8 threads take different code paths in the Kendall
    # kernel only when OpenMP is present; either way the results agree.
    set.seed(14)
    x <- matrix(rnorm(500 * 6), 500)
    a <- with_opt(list(blockqr.threads = 1L),
                             bcor(x, method = "kendall", path = "blocked"))
    b <- with_opt(list(blockqr.threads = 8L),
                             bcor(x, method = "kendall", path = "blocked"))
    expect_identical(a, b)
    with_opt(list(blockqr.threads = -1L),
                        expect_error(bcor(x, method = "kendall",
                                          path = "blocked"), "threads"))
})
