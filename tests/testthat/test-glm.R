set.seed(5)

expect_glm_equal <- function(b, a, tol = 1e-8) {
    expect_s3_class(b, class(a), exact = TRUE)
    expect_identical(names(b), names(a))
    skip_nm <- c("call", "qr", "terms", "model", "method", "control")
    for (nm in setdiff(names(a), skip_nm))
        expect_equal(b[[nm]], a[[nm]], tolerance = tol, info = nm)
    expect_identical(b$rank, a$rank)
    expect_identical(b$qr$pivot, a$qr$pivot)
    expect_identical(b$iter, a$iter)
    expect_identical(is.na(coef(b)), is.na(coef(a)))
    sb <- summary(b); sa <- summary(a)
    for (nm in setdiff(names(sa), c("call", "terms")))
        expect_equal(sb[[nm]], sa[[nm]], tolerance = tol, info = paste("summary", nm))
    expect_equal(vcov(b), vcov(a), tolerance = tol)
}

make_data <- function(n = 600) {
    d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), g = factor(sample(1:4, n, TRUE)))
    d$x3 <- d$x1 - d$x2               # aliased
    d$off <- runif(n, -0.2, 0.2)
    d$w <- sample(1:3, n, TRUE)  # integer: valid prior weights for binomial
    eta <- 0.3 + 0.5 * d$x1 - 0.4 * d$x2 + as.numeric(d$g) / 10
    d$yb <- rbinom(n, 1, plogis(eta))
    d$yp <- rpois(n, exp(eta + d$off))
    d$yg <- rnorm(n, eta)
    d$yG <- rgamma(n, shape = 3, rate = 3 / exp(eta))
    d
}

for (path in c("blocked", "base")) {
    old <- options(blockqr.path = path)
    test_that(paste("bqr_glm.fit matches glm.fit for standard families, path =", path), {
        d <- make_data()
        cases <- list(
            list(yb ~ x1 + x2 + x3 + g, binomial()),
            list(yp ~ x1 + x2 + x3 + g + offset(off), poisson()),
            list(yg ~ x1 + x2 + x3 + g, gaussian()),
            list(yG ~ x1 + x2 + g, Gamma(link = "log")),
            list(yb ~ x1 * g, binomial(link = "probit"))
        )
        for (cs in cases) {
            a <- glm(cs[[1]], family = cs[[2]], data = d, weights = w)
            b <- glm(cs[[1]], family = cs[[2]], data = d, weights = w,
                     method = bqr_glm.fit)
            expect_glm_equal(b, a)
            expect_equal(anova(b, test = "Chisq"), anova(a, test = "Chisq"),
                         tolerance = 1e-8)
            expect_equal(predict(b, d[1:5, ], type = "response", se.fit = TRUE),
                         predict(a, d[1:5, ], type = "response", se.fit = TRUE),
                         tolerance = 1e-8)
            # string form of method works too
            b2 <- glm(cs[[1]], family = cs[[2]], data = d, weights = w,
                      method = "bqr_glm.fit")
            expect_equal(coef(b2), coef(a), tolerance = 1e-8)
        }
        a <- glm(yb ~ x1 + x3 + x2, binomial(), data = d)
        expect_true(is.na(coef(a)["x2"]))
        expect_error(glm(yb ~ x1 + x3 + x2, binomial(), data = d,
                         method = bqr_glm.fit, singular.ok = FALSE),
                     "singular fit encountered")
        b <- glm(cbind(ncases, ncontrols) ~ agegp + tobgp * alcgp, data = esoph,
                 family = binomial(), method = bqr_glm.fit)
        a <- glm(cbind(ncases, ncontrols) ~ agegp + tobgp * alcgp, data = esoph,
                 family = binomial())
        expect_glm_equal(b, a)
    })
    options(old)
}

test_that("bqr_glm.fit on a large design uses the blocked path and matches", {
    n <- 4000; p <- 80
    x <- matrix(rnorm(n * p), n, p)
    x[, 40] <- x[, 1] + x[, 2]
    y <- rbinom(n, 1, plogis(drop(x[, 1:5] %*% rep(0.3, 5))))
    old <- options(blockqr.path = "auto", blockqr.work_min = 1e6)
    expect_true(bqr_use_blocked(n, p + 1))
    a <- glm(y ~ x, family = binomial())
    b <- glm(y ~ x, family = binomial(), method = bqr_glm.fit)
    options(old)
    expect_glm_equal(b, a)
})
