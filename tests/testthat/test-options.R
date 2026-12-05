# Argument and option handling shared by all functions: 'path',
# 'threads', blockqr.nb, blockqr.verbose, and the drop-in signatures.

cond_call <- function(expr) {
    e <- tryCatch(expr, error = identity)
    if (inherits(e, "error")) deparse(conditionCall(e)[[1L]]) else NA_character_
}

test_that("a bad 'path' gives one clear error naming the user's function", {
    x <- matrix(rnorm(40), 10)
    msg <- "'path' must be \"auto\", \"blocked\" or \"base\""
    calls <- list(
        bqr = quote(bqr(x, path = "nope")),
        bqr_lm_fit = quote(bqr_lm_fit(x, rnorm(10), path = "nope")),
        bcor = quote(bcor(x, path = "nope")),
        bcov = quote(bcov(x, path = "nope")),
        bvar = quote(bvar(x, path = "nope")),
        bdist = quote(bdist(x, path = "nope")),
        bscale = quote(bscale(x, path = "nope")),
        bacf = quote(bacf(x[, 1], plot = FALSE, path = "nope")),
        bfilter = quote(bfilter(1:20, rep(1, 3), path = "nope")))
    for (f in names(calls)) {
        expect_error(eval(calls[[f]]), msg, fixed = TRUE, info = f)
        expect_identical(cond_call(eval(calls[[f]])), f, info = f)
    }
    for (bad in list(NA_character_, c("auto", "base"), 1, NULL))
        expect_error(bdist(x, path = bad), msg, fixed = TRUE)
    # unique abbreviations are still accepted
    expect_identical(bqr(x, path = "bas"), qr(x))
})

test_that("a bad blockqr.path option is reported against the model fit", {
    d <- data.frame(y = rnorm(20), x = rnorm(20))
    with_opt(list(blockqr.path = "nope"), {
        expect_error(blm(y ~ x, data = d), "'path' must be", fixed = TRUE)
        expect_identical(cond_call(blm(y ~ x, data = d)), "blm")
        expect_identical(cond_call(bqr_lm.fit(cbind(1, d$x), d$y)), "bqr_lm.fit")
        expect_identical(cond_call(bcor(cbind(d$x, d$y))), "bcor")
    })
})

test_that("'threads' is validated before any hand-off to base R", {
    small <- matrix(1, 40, 10)
    big <- matrix(rnorm(400 * 10), 400)
    for (x in list(small, big)) {
        expect_error(bdist(x, threads = 0), "'threads'")
        expect_identical(cond_call(bdist(x, threads = 0)), "bdist")
    }
    for (bad in list(0, -1, "a", c(1, 2), NA))
        expect_error(bdist(small, threads = bad, path = "base"), "'threads'")
    expect_error(bfilter(1:20, rep(1, 3), threads = 0, path = "base"), "'threads'")
    expect_identical(cond_call(bfilter(1:20, rep(1, 3), threads = 0)), "bfilter")
    expect_error(bcor(small, threads = 0, path = "base"), "'threads'")
    expect_identical(cond_call(bcor(small, threads = 0)), "bcor")
    expect_error(bcov(small, method = "kendall", threads = "x"), "'threads'")
    expect_identical(cond_call(bcov(small, threads = -2)), "bcov")
})

test_that("bcor() and bcov() give identical results for any 'threads'", {
    set.seed(21)
    x <- matrix(sample(30, 300 * 7, TRUE), 300)
    x[sample(length(x), 60)] <- NA
    for (f in list(bcor, bcov))
        for (u in c("everything", "complete.obs", "pairwise.complete.obs"))
            for (m in c("kendall", "spearman")) {
                if (identical(f, bcov) && u == "pairwise.complete.obs") next
                a <- f(x, use = u, method = m, threads = 1, path = "blocked")
                b <- f(x, use = u, method = m, threads = 2, path = "blocked")
                expect_identical(a, b, info = paste(u, m))
            }
    # the argument overrides the option
    with_opt(list(blockqr.threads = -1L),
             expect_no_error(bcor(x, method = "kendall", threads = 2,
                                  path = "blocked")))
})

test_that("bqr() accepts qr()'s LAPACK and ... arguments", {
    set.seed(22)
    x <- matrix(rnorm(300 * 70), 300)
    expect_identical(bqr(x, LAPACK = TRUE), qr(x, LAPACK = TRUE))
    expect_identical(bqr(x, LAPACK = TRUE, path = "blocked"), qr(x, LAPACK = TRUE))
    expect_true(isTRUE(attr(bqr(x, LAPACK = TRUE), "useLAPACK")))
    expect_identical(bqr(x, tol = 1e-5, LAPACK = FALSE, path = "base"),
                     qr(x, tol = 1e-5, LAPACK = FALSE))
    # '...' is ignored, as in qr.default()
    expect_identical(bqr(x, foo = 1, path = "base"), qr(x, foo = 1))
    expect_equal(bqr(x, foo = 1, path = "blocked"), bqr(x, path = "blocked"))
    # positional arguments follow qr()
    expect_identical(bqr(x, 1e-7, TRUE), qr(x, 1e-7, TRUE))
})

test_that("blockqr.nb sets the default block size of every QR function", {
    set.seed(23)
    x <- matrix(rnorm(200 * 40), 200); y <- matrix(rnorm(200 * 3), 200)
    q8 <- bqr(x, nb = 8, path = "blocked")
    with_opt(list(blockqr.nb = 8L), {
        expect_identical(bqr(x, path = "blocked"), q8)
        expect_identical(bqr_lm_fit(x, y[, 1], path = "blocked"),
                         bqr_lm_fit(x, y[, 1], nb = 8, path = "blocked"))
        expect_identical(bqr_qty(q8, y), bqr_qty(q8, y, nb = 8))
        expect_identical(bqr_qy(q8, y), bqr_qy(q8, y, nb = 8))
        expect_identical(bqr_coef(q8, y), bqr_coef(q8, y, nb = 8))
    })
    with_opt(list(blockqr.nb = 0L), {
        expect_error(bqr(x, path = "blocked"), "'nb'")
        expect_error(bqr_qty(q8, y), "'nb'")
    })
})

test_that("blockqr.verbose reports the route taken with path = 'auto'", {
    set.seed(24)
    x <- matrix(rnorm(400 * 10), 400)
    d <- data.frame(y = rnorm(50), x = rnorm(50))
    with_opt(list(blockqr.path = "auto", blockqr.verbose = TRUE), {
        expect_message(bdist(x[1:10, ]), "^bdist: base R \\(stats::dist\\)")
        expect_message(with_opt(list(blockqr.dist_gram_min = 2),
                                bdist(x, threads = 1)),
                       "^bdist: blocked kernel \\(Gram path\\)")
        expect_message(bdist(x, "manhattan", threads = 1),
                       "^bdist: blocked kernel \\(direct\\)")
        expect_message(bqr(x), "^bqr: base R \\(qr\\)")
        expect_message(bqr(x, LAPACK = TRUE), "^bqr: base R \\(qr, LAPACK\\)")
        expect_message(bcor(x[1:5, 1:2]), "^bcor: base R \\(stats::cor\\)")
        expect_message(bcor(cbind(x, x, x)),
                       "^bcor: blocked kernel \\(BLAS cross products\\)")
        expect_message(bcov(x, method = "kendall"), "^bcov: blocked kernel \\(Kendall\\)")
        expect_message(bvar(x[1:5, ]), "^bvar: base R")
        expect_message(bscale(x[1:5, ]), "^bscale: base R")
        expect_message(bacf(x[, 1], plot = FALSE), "^bacf: base R \\(stats::acf\\)")
        expect_message(bacf(x[, 1], lag.max = 200, plot = FALSE),
                       "^bacf: blocked kernel \\(FFT\\)")
        expect_message(bfilter(1:20, rep(1, 3)), "^bfilter: base R")
        expect_message(bqr_lm_fit(x, x[, 1]), "^bqr_lm_fit: base R \\(\\.lm\\.fit\\)")
        expect_message(blm(y ~ x, data = d), "^blm: base R \\(\\.lm\\.fit\\)")
        expect_message(bqr_lm.fit(cbind(1, d$x), d$y), "^bqr_lm.fit: base R")
        expect_message(with_opt(list(blockqr.work_min = 1, blockqr.p_min = 2,
                                     blockqr.fast_blas = TRUE),
                                bqr_lm_fit(x, x[, 1])),
                       "^bqr_lm_fit: blocked QR")
        # glm(): one message per fit, not one per IRLS iteration
        msgs <- character()
        withCallingHandlers(
            glm(am ~ wt + hp, family = binomial, data = mtcars,
                method = "bqr_glm.fit"),
            message = function(m) {
                msgs <<- c(msgs, conditionMessage(m))
                invokeRestart("muffleMessage")
            })
        expect_identical(msgs, "bqr_glm.fit: base R (.lm.fit)\n")
    })
    # silent by default, and with a path other than "auto"
    with_opt(list(blockqr.path = "auto", blockqr.verbose = NULL),
             expect_silent(bdist(x[1:10, ])))
    with_opt(list(blockqr.verbose = TRUE), {
        expect_silent(bdist(x[1:10, ], path = "base"))
        expect_silent(bqr(x, path = "blocked"))
    })
})

test_that("each drop-in takes the arguments of the function it replaces", {
    pairs <- list(
        bqr = base::qr.default, blm = stats::lm,
        bqr_lm.fit = stats::lm.fit, bqr_lm.wfit = stats::lm.wfit,
        bqr_glm.fit = stats::glm.fit, bqr_lm_fit = stats::.lm.fit,
        bcor = stats::cor, bcov = stats::cov, bvar = stats::var,
        bdist = stats::dist, bscale = base::scale.default,
        bacf = stats::acf, bfilter = stats::filter)
    for (f in names(pairs)) {
        ours <- formals(get(f, envir = asNamespace("blockqr")))
        base <- formals(pairs[[f]])
        # every base argument, in base's order and with base's default;
        # besides them only blockqr's own (path, threads, nb, panel) and
        # the 'tol' and 'wtol' that R-devel adds to glm.fit()/lm.wfit()
        expect_identical(intersect(names(ours), names(base)), names(base),
                         info = f)
        expect_identical(as.list(ours)[names(base)], as.list(base), info = f)
        expect_true(all(setdiff(names(ours), names(base)) %in%
                        c("path", "threads", "nb", "panel", "tol", "wtol")),
                    info = f)
    }
})

test_that("wtol and tol follow R-devel's lm.wfit() and glm.fit()", {
    set.seed(3)
    x <- cbind(1, matrix(rnorm(60 * 3), 60))
    y <- rnorm(60)
    w <- runif(60)
    w[c(3, 9)] <- 1e-12
    # wtol = 0 (default): tiny weights stay in the fit
    expect_equal(bqr_lm.wfit(x, y, w)$coefficients,
                 lm.wfit(x, y, w)$coefficients, tolerance = 1e-12)
    # wtol > 0: they are dropped, with a warning, like zero weights
    expect_warning(f <- bqr_lm.wfit(x, y, w, wtol = 1e-6),
                   "treated as zero")
    w0 <- replace(w, c(3, 9), 0)
    ref <- lm.wfit(x, y, w0)
    expect_equal(f$coefficients, ref$coefficients, tolerance = 1e-12)
    expect_equal(f$residuals, ref$residuals, tolerance = 1e-12)
    expect_identical(f$weights, w)
    yb <- rpois(60, 2)
    expect_warning(g <- bqr_glm.fit(x, yb, weights = w, family = poisson(),
                                    wtol = 1e-6), "treated as zero")
    g0 <- glm.fit(x, yb, weights = w0, family = poisson())
    expect_equal(g$coefficients, g0$coefficients, tolerance = 1e-10)
    expect_identical(g$df.residual, g0$df.residual)
    # 'tol' is the rank tolerance of the least-squares step
    expect_identical(bqr_glm.fit(x, yb, family = poisson(), tol = 1e-7)$rank, 4L)
    # same AIC as this R's glm.fit() with zero weights
    expect_equal(bqr_glm.fit(x, y, weights = w0)$aic,
                 glm.fit(x, y, weights = w0)$aic)
    expect_equal(bqr_glm.fit(x, yb, weights = w0, family = poisson())$aic,
                 g0$aic)
    if (getRversion() >= "4.6.0" &&
        "wtol" %in% names(formals(stats::glm.fit))) {
        expect_equal(suppressWarnings(bqr_glm.fit(x, yb, weights = w,
                         family = poisson(), wtol = 1e-6))$aic,
                     suppressWarnings(glm.fit(x, yb, weights = w,
                         family = poisson(), wtol = 1e-6))$aic)
        expect_equal(suppressWarnings(blm(y ~ x[, -1], weights = w,
                                          wtol = 1e-6))$coefficients,
                     suppressWarnings(lm(y ~ x[, -1], weights = w,
                                         wtol = 1e-6))$coefficients,
                     ignore_attr = TRUE)
    }
})

test_that("numeric cutoff options are checked", {
    x <- matrix(rnorm(400 * 10), 400)
    opts <- list(
        blockqr.dist_work_min = quote(bdist(x, path = "auto")),
        blockqr.dist_gram_min = quote(bdist(x, path = "blocked")),
        blockqr.cov_work_min = quote(bcor(x, path = "auto")),
        blockqr.scale_min = quote(bscale(x, path = "auto")),
        blockqr.acf_fft_min_lag = quote(bacf(x[, 1], plot = FALSE, path = "auto")),
        blockqr.filter_min_len = quote(bfilter(x[, 1], rep(1, 9), path = "auto")),
        blockqr.filter_work_min = quote(bfilter(x[, 1], rep(1, 9), path = "auto")))
    for (o in names(opts))
        for (bad in list("1e5", NA, c(1, 2), NA_real_, TRUE)) {
            v <- list(bad); names(v) <- o
            with_opt(v, expect_error(eval(opts[[o]]),
                                     sprintf("option '%s' must be a single number", o),
                                     fixed = TRUE, info = o))
        }
    # Inf is a number: it switches the fast path off
    with_opt(list(blockqr.dist_work_min = Inf),
             expect_identical(bdist(x[1:50, ], path = "auto"), {
                 d <- dist(x[1:50, ]); attr(d, "call") <- quote(bdist(x = x[1:50, ], path = "auto")); d }))
})

test_that("threads must be a whole number", {
    x <- matrix(1, 40, 10)
    expect_error(bdist(x, threads = 2.5), "'threads'")
    with_opt(list(blockqr.threads = 2.5),
             expect_error(bcor(x, method = "kendall"), "'threads'"))
    expect_no_error(bdist(x, threads = 2))
})
