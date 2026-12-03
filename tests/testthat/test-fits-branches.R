# The rarely taken branches of bqr_lm.fit(), bqr_lm.wfit() and
# bqr_glm.fit() (copies of base R's code around the blocked QR): empty
# models, zero weights, error paths, step halving, boundary fits. Each is
# run through base R and blockqr and the values, warnings and errors are
# compared.

run_capture <- function(f) {
    w <- character()
    v <- withCallingHandlers(
        tryCatch(f(), error = function(e) structure(conditionMessage(e), class = "cap_err")),
        warning = function(w_) {
            w <<- c(w, conditionMessage(w_))
            invokeRestart("muffleWarning")
        })
    list(v = v, w = w)
}

fit_parts <- c("coefficients", "residuals", "fitted.values", "effects", "rank",
               "df.residual", "weights", "deviance", "null.deviance", "iter",
               "converged", "boundary", "aic", "prior.weights", "linear.predictors")

expect_same_fit <- function(base_f, fast_f, info, tol = 1e-8) {
    a <- run_capture(base_f); b <- run_capture(fast_f)
    expect_identical(b$w, a$w, info = info)
    if (inherits(a$v, "cap_err")) {
        expect_identical(unclass(b$v), unclass(a$v), info = info)
        return(invisible())
    }
    expect_false(inherits(b$v, "cap_err"), info = paste(info, unclass(b$v)))
    expect_identical(names(b$v), names(a$v), info = info)
    for (nm in intersect(fit_parts, names(a$v)))
        expect_equal(b$v[[nm]], a$v[[nm]], tolerance = tol, info = paste(info, nm))
}

test_that("bqr_lm.fit() and bqr_lm.wfit() take base R's branches", {
    set.seed(21)
    x <- cbind(1, rnorm(10), rnorm(10)); y <- rnorm(10); w <- runif(10)
    ym <- cbind(a = y, b = rnorm(10))
    cases <- list(
        "no columns"      = list(x[, 0, drop = FALSE], y),
        "no rows"         = list(x[0, , drop = FALSE], y[0]),
        "matrix y, 1 col" = list(x, cbind(y)),
        "offset"          = list(x, y, offset = rnorm(10)),
        "bad dims"        = list(x, y[-1]),
        "method"          = list(x, y, method = "chol"),
        "not a matrix"    = list(1:10, y),
        "multi y"         = list(x, ym))
    for (nm in names(cases)) {
        a <- cases[[nm]]
        expect_same_fit(function() do.call(stats::lm.fit, a),
                        function() do.call(bqr_lm.fit, a), paste("lm.fit", nm))
        aw <- c(a[1:2], list(w = if (NROW(a[[1]]) == 10) w else numeric()), a[-(1:2)])
        expect_same_fit(function() do.call(stats::lm.wfit, aw),
                        function() do.call(bqr_lm.wfit, aw), paste("lm.wfit", nm))
    }
    w0 <- w; w0[c(2, 5)] <- 0
    wcases <- list(
        "zero weights"         = list(x, y, w0),
        "zero weights, multi"  = list(x, ym, w0),
        "zero weights, rank-deficient" = list(cbind(x, x[, 2]), y, w0),
        "all zero weights"     = list(x, y, numeric(10)),
        "negative weight"      = list(x, y, replace(w, 3, -1)),
        "NA weight"            = list(x, y, replace(w, 3, NA)),
        "wrong weight length"  = list(x, y, w[-1]),
        "multi y, rank-deficient" = list(cbind(x, x[, 2]), ym, w))
    for (nm in names(wcases))
        expect_same_fit(function() do.call(stats::lm.wfit, wcases[[nm]]),
                        function() do.call(bqr_lm.wfit, wcases[[nm]]),
                        paste("lm.wfit", nm))
})

test_that("bqr_glm.fit() takes base R's branches", {
    set.seed(22)
    n <- 60
    x <- cbind(1, rnorm(n))
    yb <- rbinom(n, 1, plogis(x %*% c(-0.5, 1)))
    ysep <- as.numeric(x[, 2] > 0)                  # perfectly separated
    yp <- rpois(n, exp(x %*% c(0.5, 0.3)))
    yg <- rgamma(n, 2, 2)
    cases <- list(
        "empty model" = list(x = x[, 0, drop = FALSE], y = yb, family = binomial()),
        "empty model, offset" = list(x = x[, 0, drop = FALSE], y = yp, offset = rep(0.2, n),
                                     family = poisson()),
        "separation" = list(x = x, y = ysep, family = binomial()),
        "no convergence" = list(x = x, y = yb, family = binomial(),
                                control = list(maxit = 2, epsilon = 1e-8, trace = FALSE)),
        "trace" = list(x = x, y = yb, family = binomial(),
                       control = list(maxit = 25, epsilon = 1e-8, trace = TRUE)),
        "zero rates" = list(x = cbind(1, c(rep(-50, 10), rnorm(n - 10))),
                            y = c(rep(0, 10), rpois(n - 10, 2)), family = poisson()),
        "divergent start" = list(x = x, y = yp, family = poisson(), start = c(50, 50)),
        "out-of-bounds start" = list(x = x, y = yg, family = Gamma("identity"),
                                     start = c(-5, 0), mustart = rep(1, n)),
        "bad start length" = list(x = x, y = yb, family = binomial(), start = 1),
        "bad family" = list(x = x, y = yb, family = list()),
        "rank-deficient" = list(x = cbind(x, x[, 2]), y = yb, family = binomial()),
        "zero weights" = list(x = x, y = yb, weights = replace(rep(1, n), 1:5, 0),
                              family = binomial()),
        "etastart" = list(x = x, y = yp, family = poisson(), etastart = log(yp + 0.5)),
        "no intercept" = list(x = x[, 2, drop = FALSE], y = yb, family = binomial(),
                              intercept = FALSE),
        "not singular.ok" = list(x = cbind(x, x[, 2]), y = yb, family = binomial(),
                                 singular.ok = FALSE))
    for (nm in names(cases)) {
        a <- cases[[nm]]
        out_a <- capture.output(r <- expect_same_fit(
            function() suppressMessages(do.call(stats::glm.fit, a)),
            function() suppressMessages(do.call(bqr_glm.fit, a)),
            paste("glm.fit", nm)))
    }
    # traces print the same lines
    a <- cases[["trace"]]
    expect_identical(capture.output(bqr_glm.fit(a$x, a$y, family = binomial(), control = a$control)),
                     capture.output(stats::glm.fit(a$x, a$y, family = binomial(), control = a$control)))
})
