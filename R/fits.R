# The functions in this file are adapted from R's stats package
# (src/library/stats/R/lm.R and glm.R, R 4.5.2, Copyright (C) The R Core
# Team, GPL (>= 2)). The only change is that the weighted least-squares
# step (C routine Cdqrls) is replaced by .bqr_cdqrls(), which uses the
# blocked QR of this package (or base .lm.fit() for small problems).

#' Fitter functions for linear models using the blocked QR
#'
#' Drop-in replacements for [stats::lm.fit()] and [stats::lm.wfit()]: same
#' arguments, same return value. The code is that of R's `stats` package
#' (R 4.5.2, GPL (>= 2)) with the internal `Cdqrls` call replaced by
#' [bqr_lm_fit()]. The block size can be set with
#' `options(blockqr.nb = )`, and the blocked/base dispatch with
#' `options(blockqr.path = )`, see [bqr()].
#'
#' @inheritParams stats::lm.fit
#' @param wtol Weights of at most `wtol * sum(w)` are treated as zero, as
#'   in the `wtol` argument that R-devel adds to [stats::lm.wfit()]; the
#'   default 0 drops only zero weights, as every R version does.
#' @return See [stats::lm.fit()].
#' @examples
#' x <- cbind(1, matrix(rnorm(200 * 5), 200))
#' y <- rnorm(200)
#' all.equal(bqr_lm.fit(x, y)$coefficients, lm.fit(x, y)$coefficients)
#' w <- runif(200)
#' all.equal(bqr_lm.wfit(x, y, w)$coefficients, lm.wfit(x, y, w)$coefficients)
#' @export
bqr_lm.fit <- function(x, y, offset = NULL, method = "qr", tol = 1e-07, singular.ok = TRUE, ...) 
{
    if (is.null(n <- nrow(x))) 
        stop("'x' must be a matrix")
    if (n == 0L) 
        stop("0 (non-NA) cases")
    p <- ncol(x)
    if (p == 0L) {
        return(list(coefficients = numeric(), residuals = y, fitted.values = 0 * y, rank = 0, df.residual = length(y)))
    }
    ny <- NCOL(y)
    if (is.matrix(y) && ny == 1) 
        y <- drop(y)
    if (!is.null(offset)) 
        y <- y - offset
    if (NROW(y) != n) 
        stop("incompatible dimensions")
    if (method != "qr") 
        warning(gettextf("method = '%s' is not supported. Using 'qr'", method), domain = NA)
    chkDots(...)
    z <- .bqr_cdqrls(x, y, tol)
    if (!singular.ok && z$rank < p) 
        stop("singular fit encountered")
    coef <- z$coefficients
    pivot <- z$pivot
    r1 <- seq_len(z$rank)
    dn <- colnames(x) %||% paste0("x", 1L:p)
    nmeffects <- c(dn[pivot[r1]], rep.int("", n - z$rank))
    r2 <- if (z$rank < p) 
        (z$rank + 1L):p
    else integer()
    if (is.matrix(y)) {
        coef[r2, ] <- NA
        if (z$pivoted) 
            coef[pivot, ] <- coef
        dimnames(coef) <- list(dn, colnames(y))
        dimnames(z$effects) <- list(nmeffects, colnames(y))
    }
    else {
        coef[r2] <- NA
        if (z$pivoted) 
            coef[pivot] <- coef
        names(coef) <- dn
        names(z$effects) <- nmeffects
    }
    z$coefficients <- coef
    r1 <- y - z$residuals
    if (!is.null(offset)) 
        r1 <- r1 + offset
    if (z$pivoted) 
        colnames(z$qr) <- colnames(x)[z$pivot]
    qr <- z[c("qr", "qraux", "pivot", "tol", "rank")]
    c(z[c("coefficients", "residuals", "effects", "rank")], list(fitted.values = r1, assign = attr(x, "assign"), qr = structure(qr, class = "qr"), df.residual = n - z$rank))
}

#' @rdname bqr_lm.fit
#' @export
bqr_lm.wfit <- function(x, y, w, offset = NULL, method = "qr", tol = 1e-07, wtol = 0, singular.ok = TRUE, ...) 
{
    if (is.null(n <- nrow(x))) 
        stop("'x' must be a matrix")
    if (n == 0) 
        stop("0 (non-NA) cases")
    ny <- NCOL(y)
    if (is.matrix(y) && ny == 1L) 
        y <- drop(y)
    if (!is.null(offset)) 
        y <- y - offset
    if (NROW(y) != n || length(w) != n) 
        stop("incompatible dimensions")
    if (any(w < 0 | is.na(w))) 
        stop("missing or negative weights not allowed")
    if (method != "qr") 
        warning(gettextf("method = '%s' is not supported. Using 'qr'", method), domain = NA)
    chkDots(...)
    x.asgn <- attr(x, "assign")
    # 'wtol' as in R-devel's lm.wfit(): weights <= wtol * sum(w) count as zero
    wtol.sw <- wtol * sum(w)
    zero.weights <- any(w <= wtol.sw)
    if (zero.weights) {
        if (wtol > 0)
            warning(gettextf("weights smaller than tolerance wtol*sum(w) = %g treated as zero", wtol.sw), domain = NA)
        save.r <- y
        save.f <- y
        save.w <- w
        ok <- w > wtol.sw
        nok <- !ok
        w <- w[ok]
        x0 <- x[!ok, , drop = FALSE]
        x <- x[ok, , drop = FALSE]
        n <- nrow(x)
        y0 <- if (ny > 1L) 
            y[!ok, , drop = FALSE]
        else y[!ok]
        y <- if (ny > 1L) 
            y[ok, , drop = FALSE]
        else y[ok]
    }
    p <- ncol(x)
    if (p == 0) {
        return(list(coefficients = numeric(), residuals = y, fitted.values = 0 * y, weights = w, rank = 0L, df.residual = length(y)))
    }
    if (n == 0) {
        return(list(coefficients = rep(NA_real_, p), residuals = y, fitted.values = 0 * y, weights = w, rank = 0L, df.residual = 0L))
    }
    wts <- sqrt(w)
    z <- .bqr_cdqrls(x * wts, y * wts, tol)
    if (!singular.ok && z$rank < p) 
        stop("singular fit encountered")
    coef <- z$coefficients
    pivot <- z$pivot
    r1 <- seq_len(z$rank)
    dn <- colnames(x) %||% paste0("x", 1L:p)
    nmeffects <- c(dn[pivot[r1]], rep.int("", n - z$rank))
    r2 <- if (z$rank < p) 
        (z$rank + 1L):p
    else integer()
    if (is.matrix(y)) {
        coef[r2, ] <- NA
        if (z$pivoted) 
            coef[pivot, ] <- coef
        dimnames(coef) <- list(dn, colnames(y))
        dimnames(z$effects) <- list(nmeffects, colnames(y))
    }
    else {
        coef[r2] <- NA
        if (z$pivoted) 
            coef[pivot] <- coef
        names(coef) <- dn
        names(z$effects) <- nmeffects
    }
    z$coefficients <- coef
    z$residuals <- z$residuals/wts
    z$fitted.values <- y - z$residuals
    z$weights <- w
    if (zero.weights) {
        coef[is.na(coef)] <- 0
        f0 <- x0 %*% coef
        if (ny > 1) {
            save.r[ok, ] <- z$residuals
            save.r[nok, ] <- y0 - f0
            save.f[ok, ] <- z$fitted.values
            save.f[nok, ] <- f0
        }
        else {
            save.r[ok] <- z$residuals
            save.r[nok] <- y0 - f0
            save.f[ok] <- z$fitted.values
            save.f[nok] <- f0
        }
        z$residuals <- save.r
        z$fitted.values <- save.f
        z$weights <- save.w
    }
    if (!is.null(offset)) 
        z$fitted.values <- z$fitted.values + offset
    if (z$pivoted) 
        colnames(z$qr) <- colnames(x)[z$pivot]
    qr <- z[c("qr", "qraux", "pivot", "tol", "rank")]
    c(z[c("coefficients", "residuals", "fitted.values", "effects", "weights", "rank")], list(assign = x.asgn, qr = structure(qr, class = "qr"), df.residual = n - z$rank))
}

#' Fitter function for GLMs using the blocked QR
#'
#' A drop-in replacement for [stats::glm.fit()], meant to be used as
#' `glm(..., method = "bqr_glm.fit")` (with blockqr attached) or
#' `glm(..., method = bqr_glm.fit)`. The string form is preferable: with the
#' function form `glm()` stores the whole function in `fit$method`. Either
#' way `glm()` does not fill in defaults for `fit$control` (it only does so
#' for `"glm.fit"`). It runs
#' the same IRLS iterations as `glm.fit()`; the weighted least-squares
#' step of each iteration uses [bqr_lm_fit()] instead of R's internal
#' `Cdqrls`. The code is that of R's `stats` package (R 4.5.2,
#' GPL (>= 2)) with only that call replaced.
#'
#' @inheritParams stats::glm.fit
#' @param tol Tolerance for the rank decision in the least-squares step;
#'   by default `min(1e-7, control$epsilon / 1000)`, as in every R version.
#' @param wtol Prior weights of at most `wtol * sum(weights)` are treated
#'   as zero. These two arguments match those that R-devel adds to
#'   [stats::glm.fit()] (and that `glm.control()` there accepts); with
#'   them, R-devel also leaves cases with zero prior weight out of the AIC,
#'   and `bqr_glm.fit()` does so on exactly the R versions that do.
#' @return See [stats::glm.fit()].
#' @examples
#' fit <- glm(cbind(ncases, ncontrols) ~ agegp + tobgp + alcgp,
#'            data = esoph, family = binomial(), method = "bqr_glm.fit")
#' ref <- glm(cbind(ncases, ncontrols) ~ agegp + tobgp + alcgp,
#'            data = esoph, family = binomial())
#' all.equal(coef(fit), coef(ref))
#' @export
bqr_glm.fit <- function(x, y, weights = rep.int(1, nobs), start = NULL, etastart = NULL, mustart = NULL, offset = rep.int(0, nobs), family = gaussian(), control = list(), intercept = TRUE, tol = control$tol %||% min(1e-7, control$epsilon/1000), wtol = control$wtol %||% 0, singular.ok = TRUE) 
{
    control <- do.call("glm.control", control)
    x <- as.matrix(x)
    xnames <- dimnames(x)[[2L]]
    ynames <- if (is.matrix(y)) 
        rownames(y)
    else names(y)
    conv <- FALSE
    nobs <- NROW(y)
    nvars <- ncol(x)
    EMPTY <- nvars == 0
    if (is.null(weights)) 
        weights <- rep.int(1, nobs)
    if (is.null(offset)) 
        offset <- rep.int(0, nobs)
    variance <- family$variance
    linkinv <- family$linkinv
    if (!is.function(variance) || !is.function(linkinv)) 
        stop("'family' argument seems not to be a valid family object", call. = FALSE)
    dev.resids <- family$dev.resids
    aic <- family$aic
    mu.eta <- family$mu.eta
    valideta <- family$valideta %||% function(eta) TRUE
    validmu <- family$validmu %||% function(mu) TRUE
    if (is.null(mustart)) {
        eval(family$initialize)
    }
    else {
        mukeep <- mustart
        eval(family$initialize)
        mustart <- mukeep
    }
    if (EMPTY) {
        eta <- rep.int(0, nobs) + offset
        if (!valideta(eta)) 
            stop("invalid linear predictor values in empty model", call. = FALSE)
        mu <- linkinv(eta)
        if (!validmu(mu)) 
            stop("invalid fitted means in empty model", call. = FALSE)
        dev <- sum(dev.resids(y, mu, weights))
        w <- sqrt((weights * mu.eta(eta)^2)/variance(mu))
        residuals <- (y - mu)/mu.eta(eta)
        good <- rep_len(TRUE, length(residuals))
        boundary <- conv <- TRUE
        w0 <- FALSE
        coef <- numeric()
        iter <- 0L
    }
    else {
        coefold <- NULL
        eta <- etastart %||% {
            if (!is.null(start)) 
                if (length(start) != nvars) 
                  stop(gettextf("length of 'start' should equal %d and correspond to initial coefs for %s", nvars, paste(deparse(xnames), collapse = ", ")), domain = NA)
                else {
                  coefold <- start
                  offset + as.vector(if (NCOL(x) == 1L) 
                    x * start
                  else x %*% start)
                }
            else family$linkfun(mustart)
        }
        mu <- linkinv(eta)
        if (!(validmu(mu) && valideta(eta))) 
            stop("cannot find valid starting values: please specify some", call. = FALSE)
        devold <- sum(dev.resids(y, mu, weights))
        boundary <- conv <- FALSE
        # 'wtol' as in R-devel's glm.fit(); with wtol = 0 this is weights == 0
        wtol.sw <- wtol * sum(weights)
        w0 <- weights <= wtol.sw
        nw0 <- !w0
        if (any(w0) && wtol > 0)
            warning(gettextf("weights smaller than tolerance wtol*sum(w) = %g treated as zero", wtol.sw), domain = NA)
        for (iter in 1L:control$maxit) {
            good <- nw0
            varmu <- variance(mu)[good]
            if (anyNA(varmu)) 
                stop("NAs in V(mu)")
            if (any(varmu == 0)) 
                stop("0s in V(mu)")
            mu.eta.val <- mu.eta(eta)
            if (any(is.na(mu.eta.val[good]))) 
                stop("NAs in d(mu)/d(eta)")
            good <- nw0 & (mu.eta.val != 0)
            if (all(!good)) {
                conv <- FALSE
                warning(gettextf("no observations informative at iteration %d", iter), domain = NA)
                break
            }
            z <- (eta - offset)[good] + (y - mu)[good]/mu.eta.val[good]
            w <- sqrt((weights[good] * mu.eta.val[good]^2)/variance(mu)[good])
            fit <- .bqr_cdqrls(x[good, , drop = FALSE] * w, z * w, tol)
            if (any(!is.finite(fit$coefficients))) {
                conv <- FALSE
                warning(gettextf("non-finite coefficients at iteration %d", iter), domain = NA)
                break
            }
            if (nobs < fit$rank) 
                stop(sprintf(ngettext(nobs, "X matrix has rank %d, but only %d observation", "X matrix has rank %d, but only %d observations"), fit$rank, nobs), domain = NA)
            if (!singular.ok && fit$rank < nvars) 
                stop("singular fit encountered")
            start[fit$pivot] <- fit$coefficients
            eta <- drop(x %*% start)
            mu <- linkinv(eta <- eta + offset)
            dev <- sum(dev.resids(y, mu, weights))
            if (control$trace) 
                cat("Deviance = ", dev, " Iterations - ", iter, "\n", sep = "")
            boundary <- FALSE
            if (!is.finite(dev)) {
                if (is.null(coefold)) 
                  stop("no valid set of coefficients has been found: please supply starting values", call. = FALSE)
                warning("step size truncated due to divergence", call. = FALSE)
                ii <- 1
                while (!is.finite(dev)) {
                  if (ii > control$maxit) 
                    stop("inner loop 1; cannot correct step size", call. = FALSE)
                  ii <- ii + 1
                  start <- (start + coefold)/2
                  eta <- drop(x %*% start)
                  mu <- linkinv(eta <- eta + offset)
                  dev <- sum(dev.resids(y, mu, weights))
                }
                boundary <- TRUE
                if (control$trace) 
                  cat("Step halved: new deviance = ", dev, "\n", sep = "")
            }
            if (!(valideta(eta) && validmu(mu))) {
                if (is.null(coefold)) 
                  stop("no valid set of coefficients has been found: please supply starting values", call. = FALSE)
                warning("step size truncated: out of bounds", call. = FALSE)
                ii <- 1
                while (!(valideta(eta) && validmu(mu))) {
                  if (ii > control$maxit) 
                    stop("inner loop 2; cannot correct step size", call. = FALSE)
                  ii <- ii + 1
                  start <- (start + coefold)/2
                  eta <- drop(x %*% start)
                  mu <- linkinv(eta <- eta + offset)
                }
                boundary <- TRUE
                dev <- sum(dev.resids(y, mu, weights))
                if (control$trace) 
                  cat("Step halved: new deviance = ", dev, "\n", sep = "")
            }
            if (abs(dev - devold)/(0.1 + abs(dev)) < control$epsilon) {
                conv <- TRUE
                coef <- start
                break
            }
            else {
                devold <- dev
                coef <- coefold <- start
            }
        }
        if (!conv) 
            warning("glm.fit: algorithm did not converge", call. = FALSE)
        if (boundary) 
            warning("glm.fit: algorithm stopped at boundary value", call. = FALSE)
        eps <- 10 * .Machine$double.eps
        if (family$family == "binomial") {
            if (any(mu > 1 - eps) || any(mu < eps)) 
                warning("glm.fit: fitted probabilities numerically 0 or 1 occurred", call. = FALSE)
        }
        if (family$family == "poisson") {
            if (any(mu < eps)) 
                warning("glm.fit: fitted rates numerically 0 occurred", call. = FALSE)
        }
        if (fit$rank < nvars) 
            coef[fit$pivot][seq.int(fit$rank + 1, nvars)] <- NA
        xxnames <- xnames[fit$pivot]
        residuals <- (y - mu)/mu.eta(eta)
        fit$qr <- as.matrix(fit$qr)
        nr <- min(sum(good), nvars)
        if (nr < nvars) {
            Rmat <- diag(nvars)
            Rmat[1L:nr, 1L:nvars] <- fit$qr[1L:nr, 1L:nvars]
        }
        else Rmat <- fit$qr[1L:nvars, 1L:nvars]
        Rmat <- as.matrix(Rmat)
        Rmat[row(Rmat) > col(Rmat)] <- 0
        names(coef) <- xnames
        colnames(fit$qr) <- xxnames
        dimnames(Rmat) <- list(xxnames, xxnames)
    }
    names(residuals) <- ynames
    names(mu) <- ynames
    names(eta) <- ynames
    wt <- rep.int(0, nobs)
    wt[good] <- w^2
    names(wt) <- ynames
    names(weights) <- ynames
    names(y) <- ynames
    if (!EMPTY) 
        names(fit$effects) <- c(xxnames[seq_len(fit$rank)], rep.int("", sum(good) - fit$rank))
    wtdmu <- if (intercept) 
        sum(weights * y)/sum(weights)
    else linkinv(offset)
    nulldev <- sum(dev.resids(y, wtdmu, weights))
    n.ok <- nobs - sum(w0)
    nulldf <- n.ok - as.integer(intercept)
    rank <- if (EMPTY) 
        0
    else fit$rank
    resdf <- n.ok - rank
    # R-devel leaves cases with zero prior weight out of the AIC
    # (PR#16008); older R does not. Follow the running R.
    aic.model <- if (any(w0) && .glm_aic_drops_zero_weights()) {
        nw0 <- !w0
        aic(y[nw0], if (length(n) == nobs) n[nw0] else n, mu[nw0], weights[nw0], dev) + 2 * rank
    } else aic(y, n, mu, weights, dev) + 2 * rank
    list(coefficients = coef, residuals = residuals, fitted.values = mu, effects = if (!EMPTY) fit$effects, R = if (!EMPTY) Rmat, rank = rank, qr = if (!EMPTY) structure(fit[c("qr", "rank", "qraux", "pivot", "tol")], class = "qr"), family = family, linear.predictors = eta, deviance = dev, aic = aic.model, null.deviance = nulldev, iter = iter, weights = wt, prior.weights = weights, df.residual = resdf, df.null = nulldf, y = y, converged = conv, boundary = boundary)
}


# Does this R's glm.fit() have 'wtol' (R-devel, 2026), and with it the AIC that
# leaves out cases with zero prior weight?
.glm_aic_drops_zero_weights <- function()
    "wtol" %in% names(formals(stats::glm.fit))

# local copy so that R (>= 4.1) without base::`%||%` works
`%||%` <- function(x, y) if (is.null(x)) y else x

# 'n' is created inside bqr_glm.fit() by eval(family$initialize), exactly
# as in stats::glm.fit()
utils::globalVariables("n")
