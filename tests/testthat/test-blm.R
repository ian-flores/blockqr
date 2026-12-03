set.seed(11)

# compare everything of an lm fit that is not just the call
expect_lm_equal <- function(b, a, tol = 1e-10) {
    expect_s3_class(b, class(a), exact = TRUE)
    expect_identical(names(b), names(a))
    for (nm in setdiff(names(a), c("call", "qr", "terms", "model"))) {
        expect_equal(b[[nm]], a[[nm]], tolerance = tol, info = nm)
    }
    expect_identical(b$rank, a$rank)
    expect_identical(b$qr$pivot, a$qr$pivot)
    expect_identical(b$qr$rank, a$qr$rank)
    k <- a$rank
    expect_equal(b$qr$qr[, seq_len(k)], a$qr$qr[, seq_len(k)], tolerance = tol)
    expect_equal(b$qr$qraux[seq_len(k)], a$qr$qraux[seq_len(k)], tolerance = tol)
    expect_identical(b$model, a$model)
    expect_identical(b$terms, a$terms)
    expect_identical(is.na(coef(b)), is.na(coef(a)))
    sb <- summary(b); sa <- summary(a)
    if (inherits(a, "mlm")) {
        sb <- lapply(sb, function(s) { s$call <- NULL; s })
        sa <- lapply(sa, function(s) { s$call <- NULL; s })
        expect_equal(sb, sa, tolerance = tol)
        return(invisible())
    }
    for (nm in setdiff(names(sa), c("call", "terms"))) {
        expect_equal(sb[[nm]], sa[[nm]], tolerance = tol, info = paste("summary", nm))
    }
    if (!inherits(a, "mlm")) {
        expect_equal(anova(b), anova(a), tolerance = tol)
        expect_equal(vcov(b), vcov(a), tolerance = tol)
        expect_equal(confint(b), confint(a), tolerance = tol)
        expect_equal(hatvalues(b), hatvalues(a), tolerance = tol)
        expect_equal(rstandard(b), rstandard(a), tolerance = tol)
        expect_equal(cooks.distance(b), cooks.distance(a), tolerance = tol)
    }
}

for (path in c("blocked", "base")) {
    old <- options(blockqr.path = path)

    test_that(paste("blm matches lm on mtcars with aliasing, path =", path), {
        d <- mtcars
        d$cyl <- factor(d$cyl)
        d$hp2 <- 2 * d$hp - d$wt
        d$cyl2 <- d$cyl
        f <- mpg ~ cyl + hp + wt + hp2 + cyl2 + qsec + am
        b <- blm(f, data = d); a <- lm(f, data = d)
        expect_lm_equal(b, a)
        expect_true(all(is.na(coef(b)[c("hp2", "cyl26", "cyl28")])))
        nd <- d[1:5, ]
        suppressWarnings({
            pb <- predict(b, nd, se.fit = TRUE, interval = "confidence")
            pa <- predict(a, nd, se.fit = TRUE, interval = "confidence")
        })
        expect_equal(pb, pa, tolerance = 1e-10)
        expect_error(blm(f, data = d, singular.ok = FALSE), "singular fit encountered")
        expect_error(lm(f, data = d, singular.ok = FALSE), "singular fit encountered")
    })

    test_that(paste("blm matches lm on iris with factors and interactions, path =", path), {
        for (f in list(Sepal.Length ~ Species * Petal.Width + Sepal.Width,
                       Sepal.Length ~ 0 + Species + Petal.Length,
                       cbind(Sepal.Length, Sepal.Width) ~ Species + Petal.Length)) {
            b <- blm(f, data = iris); a <- lm(f, data = iris)
            expect_lm_equal(b, a)
            if (!inherits(a, "mlm")) {
                expect_equal(predict(b, iris[c(1, 51, 101), ], se.fit = TRUE),
                             predict(a, iris[c(1, 51, 101), ], se.fit = TRUE),
                             tolerance = 1e-10)
                expect_equal(anova(b, update(b, . ~ . - Petal.Length)),
                             anova(a, update(a, . ~ . - Petal.Length)),
                             tolerance = 1e-10)
            }
        }
    })

    test_that(paste("blm weights, offsets, subset, na.action, path =", path), {
        d <- mtcars
        d$w <- runif(nrow(d), 0.5, 2)
        d$w[3] <- 0
        d$o <- rnorm(nrow(d))
        d$hp[5] <- NA
        f <- mpg ~ factor(gear) + hp + wt + offset(o)
        b <- blm(f, data = d, weights = w); a <- lm(f, data = d, weights = w)
        expect_lm_equal(b, a)
        b <- blm(mpg ~ hp + wt, data = d, offset = o, subset = cyl != 6,
                 na.action = na.exclude)
        a <- lm(mpg ~ hp + wt, data = d, offset = o, subset = cyl != 6,
                na.action = na.exclude)
        expect_lm_equal(b, a)
        expect_equal(residuals(b), residuals(a), tolerance = 1e-10)
        b <- blm(mpg ~ hp, data = d, x = TRUE, y = TRUE, qr = FALSE, model = FALSE)
        a <- lm(mpg ~ hp, data = d, x = TRUE, y = TRUE, qr = FALSE, model = FALSE)
        expect_identical(names(b), names(a))
        expect_equal(b$x, a$x); expect_equal(b$y, a$y)
        expect_identical(blm(mpg ~ hp, data = d, method = "model.frame"),
                         lm(mpg ~ hp, data = d, method = "model.frame"))
        b <- blm(mpg ~ 0, data = d); a <- lm(mpg ~ 0, data = d)
        expect_equal(residuals(b), residuals(a))
    })

    options(old)
}

test_that("blm matches lm on a large simulated design (blocked path)", {
    n <- 5000; p <- 120
    d <- as.data.frame(matrix(rnorm(n * p), n, p))
    d$g <- factor(sample(letters[1:6], n, TRUE))
    d$V50 <- d$V1 + d$V2            # aliased
    d$y <- rnorm(n) + d$V3
    f <- y ~ .
    old <- options(blockqr.path = "auto", blockqr.work_min = 1e6)
    on.exit(options(old))
    b <- blm(f, data = d); a <- lm(f, data = d)
    expect_true(bqr_use_blocked(n, ncol(model.matrix(a))))
    expect_lm_equal(b, a)
    w <- runif(n)
    b <- blm(f, data = d, weights = w); a <- lm(f, data = d, weights = w)
    expect_lm_equal(b, a)
})

test_that("bqr_lm.fit / bqr_lm.wfit match lm.fit / lm.wfit", {
    x <- cbind(1, matrix(rnorm(400 * 60), 400))
    x[, 30] <- x[, 2]
    y <- rnorm(400); w <- runif(400); w[1:3] <- 0
    for (path in c("blocked", "base")) {
        old <- options(blockqr.path = path)
        b <- bqr_lm.fit(x, y); a <- lm.fit(x, y)
        expect_identical(names(b), names(a))
        nq <- setdiff(names(a), "qr")
        expect_equal(b[nq], a[nq], tolerance = 1e-10)
        k <- a$rank
        expect_identical(b$qr$pivot, a$qr$pivot)
        expect_equal(b$qr$qr[, 1:k], a$qr$qr[, 1:k], tolerance = 1e-10)
        Y <- cbind(y, rnorm(400))
        b <- bqr_lm.fit(x, Y); a <- lm.fit(x, Y)
        expect_equal(b$coefficients, a$coefficients, tolerance = 1e-10)
        b <- bqr_lm.wfit(x, y, w, offset = y / 3); a <- lm.wfit(x, y, w, offset = y / 3)
        expect_equal(b$coefficients, a$coefficients, tolerance = 1e-10)
        expect_equal(b$residuals, a$residuals, tolerance = 1e-10)
        expect_equal(b$effects, a$effects, tolerance = 1e-10)
        options(old)
    }
})

test_that("fitting responses together gives the same bits as one at a time", {
    # as in base R, where each column of y goes through dqrsl on its own
    # (forecast's tests rely on this)
    set.seed(31)
    n <- 500
    d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n))
    Y <- cbind(a = rnorm(n) * 1e3 + 10, b = rnorm(n), c = d$x1 * 3 + rnorm(n) * 1e-3)
    joint <- blm(Y ~ x1 + x2 + x3, d)
    for (j in colnames(Y)) {
        one <- blm(Y[, j] ~ x1 + x2 + x3, d)
        expect_identical(unname(coef(joint)[, j]), unname(coef(one)), info = j)
        expect_identical(unname(residuals(joint)[, j]), unname(residuals(one)), info = j)
        expect_identical(unname(fitted(joint)[, j]), unname(fitted(one)), info = j)
    }
    X <- cbind(1, matrix(rnorm(n * 40), n))
    jf <- bqr_lm.fit(X, Y)
    for (j in seq_len(ncol(Y)))
        expect_identical(unname(jf$coefficients[, j]), unname(bqr_lm.fit(X, Y[, j])$coefficients))
    jf <- bqr_lm_fit(X, Y, path = "blocked")
    for (j in seq_len(ncol(Y)))
        expect_identical(unname(jf$coefficients[, j]),
                         unname(bqr_lm_fit(X, Y[, j], path = "blocked")$coefficients))
})
