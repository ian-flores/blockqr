test_that("bqr_use_blocked implements the documented rule", {
    # the tall-matrix condition depends on the BLAS; tested separately
    old0 <- options(blockqr.tall_max = Inf)
    on.exit(options(old0), add = TRUE)
    expect_false(bqr_use_blocked(1000, 10))
    expect_false(bqr_use_blocked(1e5, 20))       # p < p_min
    expect_false(bqr_use_blocked(1e5, 50))       # p < p_min (64)
    expect_false(bqr_use_blocked(1e4, 100))      # n p^2 = 1e8 < 2e8
    expect_true(bqr_use_blocked(1e5, 64))
    expect_true(bqr_use_blocked(1e4, 200))
    expect_false(bqr_use_blocked(10, 1e4))       # n < p_min
    expect_true(bqr_use_blocked(1e4, 100, work_min = 1e7))
    expect_true(bqr_use_blocked(1e3, 500))       # n p^2 = 2.5e8
    old <- options(blockqr.p_min = 5, blockqr.work_min = 1)
    on.exit(options(old), add = TRUE)
    expect_true(bqr_use_blocked(10, 5))
})

test_that("bqr_use_blocked's thresholds and options are validated", {
    expect_error(bqr_use_blocked(1e5, 200, tall_max = NA), "tall_max")
    expect_error(bqr_use_blocked(1e5, 200, tall_max = c(1, 2)), "tall_max")
    expect_error(bqr_use_blocked(1e5, 200, tall_p_min = "a"), "tall_p_min")
    with_opt(list(blockqr.p_min = "a"),
             expect_error(bqr_use_blocked(1e5, 200), "blockqr"))
    with_opt(list(blockqr.p_min = NULL, blockqr.work_min = NA),
             expect_error(bqr_use_blocked(1e5, 200), "blockqr"))
})

test_that("bqr_use_blocked: tall_max limits n / p", {
    # explicit arguments: independent of the machine's BLAS
    expect_true(bqr_use_blocked(1e5, 200, tall_max = Inf))
    expect_true(bqr_use_blocked(1e5, 200, tall_max = 500))    # n / p == 500
    expect_false(bqr_use_blocked(1e5, 200, tall_max = 499))
    expect_false(bqr_use_blocked(1e6, 200, tall_max = 300))
    expect_true(bqr_use_blocked(6e4, 200, tall_max = 300))
    # from tall_p_min columns the height does not matter
    expect_true(bqr_use_blocked(1e6, 300, tall_max = 300))
    expect_true(bqr_use_blocked(1e6, 299, tall_max = 300, tall_p_min = 299))
    expect_false(bqr_use_blocked(1e6, 299, tall_max = 300))
    expect_false(bqr_use_blocked(1e6, 500, tall_max = 300, tall_p_min = Inf))
    # the other conditions still apply
    expect_false(bqr_use_blocked(1e4, 50, tall_max = Inf))
    old <- options(blockqr.tall_max = 100, blockqr.tall_p_min = NULL)
    on.exit(options(old))
    expect_false(bqr_use_blocked(1e5, 200))
    expect_true(bqr_use_blocked(2e4, 200))
    expect_true(bqr_use_blocked(1e7, 300))
    options(blockqr.tall_p_min = 400)
    expect_false(bqr_use_blocked(1e7, 300))
    options(blockqr.tall_max = Inf)
    expect_true(bqr_use_blocked(1e7, 200))
})

test_that("tall_max default depends on the OS and the BLAS thread count", {
    f <- blockqr:::.tall_max_default
    expect_length(f(), 1L)
    expect_identical(f("linux-gnu", 8L), 300)
    expect_identical(f("linux-gnu", 1L), Inf)
    expect_identical(f("linux-gnu", -1L), Inf)
    expect_identical(f("darwin20", 1L), 1e4)
    expect_identical(f("darwin20", 8L), 1e4)
    expect_identical(f("darwin20", -1L), 1e4)
    expect_identical(f("mingw32", 8L), Inf)
    old <- options(blockqr.tall_max = NULL, blockqr.fast_blas = TRUE)
    on.exit(options(old))
    if (startsWith(R.version$os, "darwin")) {
        expect_true(bqr_use_blocked(1e6, 100))     # n / p == 10,000
        expect_false(bqr_use_blocked(2e6, 100))
        expect_false(bqr_use_blocked(1e6, 64))
        expect_true(bqr_use_blocked(1e7, 300))     # tall_p_min still applies
    }
})

test_that("the BLAS thread query returns a single integer, >= 1 or -1", {
    b <- blockqr:::.blas_threads()
    expect_type(b, "integer")
    expect_length(b, 1L)
    expect_true(b >= 1L || b == -1L)
    expect_identical(blockqr:::.blas_threads(), b)   # stable between calls
})

test_that("auto path follows tall_max in bqr, bqr_lm_fit and bqr_lm.fit", {
    x <- matrix(rnorm(400 * 40), 400, 40)
    y <- rnorm(400)
    old <- options(blockqr.path = "auto", blockqr.work_min = 1,
                   blockqr.p_min = 32, blockqr.tall_max = 5,
                   blockqr.tall_p_min = Inf)            # n / p = 10 > 5: base
    on.exit(options(old))
    expect_identical(bqr(x), qr(x))
    expect_identical(bqr_lm_fit(x, y), .lm.fit(x, y))
    expect_identical(bqr_lm.fit(x, y), lm.fit(x, y))
    options(blockqr.tall_max = 10)                   # n / p = 10: blocked
    expect_identical(bqr(x), bqr(x, path = "blocked"))
    expect_identical(bqr_lm_fit(x, y), bqr_lm_fit(x, y, path = "blocked"))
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
})

test_that("fast_blas = FALSE sends everything to base R", {
    expect_true(bqr_use_blocked(1e4, 500, fast_blas = TRUE))
    expect_false(bqr_use_blocked(1e4, 500, fast_blas = FALSE))
    with_opt(list(blockqr.fast_blas = FALSE),
             expect_false(bqr_use_blocked(1e4, 500)))
    expect_error(bqr_use_blocked(1e4, 500, fast_blas = NA), "fast_blas")
    expect_error(bqr_use_blocked(1e4, 500, fast_blas = "yes"), "fast_blas")
    x <- matrix(rnorm(400 * 70), 400)
    with_opt(list(blockqr.path = "auto", blockqr.fast_blas = FALSE,
                  blockqr.work_min = 1),
             expect_identical(bqr(x), qr(x, LAPACK = FALSE)))
})

test_that("reference BLAS detection from the library path", {
    # threads = -1: as a BLAS that reports no thread count (a threaded BLAS
    # is never reference), so the path rules are tested with every BLAS
    is_ref <- function(path, windows = FALSE)
        blockqr:::.blas_is_reference(path, windows, threads = -1L)
    expect_false(blockqr:::.blas_is_reference("/usr/lib64/libblas.so.3",
                                              FALSE, threads = 4L))
    expect_true(is_ref("/usr/lib/aarch64-linux-gnu/blas/libblas.so.3.12.1"))
    expect_true(is_ref("/usr/lib64/libblas.so.3"))
    expect_true(is_ref("/Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRblas.0.dylib"))
    expect_true(is_ref("/opt/R/4.6.2/lib/R/lib/libRblas.so"))
    expect_true(is_ref("", windows = TRUE))
    # R built with --disable-BLAS-shlib: the internal BLAS is in libR
    expect_true(is_ref("/usr/local/lib/R/lib/libR.so"))
    expect_true(is_ref("/Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libR.dylib"))
    expect_false(is_ref("/Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRblas.vecLib.dylib"))
    expect_false(is_ref("/System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/libBLAS.dylib"))
    expect_false(is_ref("/usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3"))
    expect_false(is_ref("/usr/lib/x86_64-linux-gnu/atlas/libblas.so.3"))
    expect_false(is_ref("C:/Program Files/R/bin/x64/mkl_rt.dll", windows = TRUE))
    expect_false(is_ref(""))
    expect_type(blockqr:::.blas_is_reference(), "logical")
})
