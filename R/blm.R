#' Fit linear models with the blocked QR
#'
#' `blm()` has the same interface and return value as [stats::lm()]: it
#' returns a genuine `"lm"` (or `"mlm"`) object, so [summary.lm()],
#' [anova()], [predict.lm()], [confint()], [vcov()], [plot.lm()] and other
#' methods work unchanged. The only difference is the least-squares step:
#' when [bqr_use_blocked()] says blocking pays off for the model matrix
#' (or always, with `options(blockqr.path = "blocked")`), it uses the
#' blocked Householder QR of [bqr()], with `dqrdc2` pivoting semantics;
#' otherwise it runs base R's own code (`.lm.fit()`, R's unblocked LINPACK
#' routine), exactly as `lm()` does. `blm()` has no `path` argument (it
#' would clash with `lm()`'s interface); the choice is made by
#' `options(blockqr.path = )`, see [bqr()].
#'
#' `lm()` has no hook for a fitting method, hence a separate function.
#' Only `method = "qr"` (and `"model.frame"`) are supported, as in `lm()`.
#' For `glm()` use `method = "bqr_glm.fit"`.
#'
#' @inheritParams stats::lm
#' @return An object of class `"lm"` (or `c("mlm", "lm")`), see
#'   [stats::lm()]. The `call` component records the call to `blm()`.
#' @seealso [stats::lm()], [bqr_lm.fit()], [bqr_glm.fit()]
#' @examples
#' fit <- blm(mpg ~ factor(cyl) + hp + wt, data = mtcars)
#' all.equal(coef(fit), coef(lm(mpg ~ factor(cyl) + hp + wt, data = mtcars)))
#' summary(fit)
#' anova(fit)
#' @export
blm <- function(formula, data, subset, weights, na.action, method = "qr",
                model = TRUE, x = FALSE, y = FALSE, qr = TRUE,
                singular.ok = TRUE, contrasts = NULL, offset, ...)
{
    ret.x <- x
    ret.y <- y
    cl <- match.call()
    mf <- match.call(expand.dots = FALSE)
    m <- match(c("formula", "data", "subset", "weights", "na.action",
                 "offset"), names(mf), 0L)
    mf <- mf[c(1L, m)]
    mf$drop.unused.levels <- TRUE
    mf[[1L]] <- quote(stats::model.frame)
    mf <- eval(mf, parent.frame())
    if (method == "model.frame")
        return(mf)
    else if (method != "qr")
        warning(gettextf("method = '%s' is not supported. Using 'qr'", method),
                domain = NA)
    mt <- attr(mf, "terms")
    y <- model.response(mf, "numeric")
    w <- as.vector(model.weights(mf))
    if (!is.null(w) && !is.numeric(w))
        stop("'weights' must be a numeric vector")
    offset <- model.offset(mf)
    mlm <- is.matrix(y)
    ny <- if (mlm) nrow(y) else length(y)
    if (!is.null(offset)) {
        if (!mlm) offset <- as.vector(offset)
        if (NROW(offset) != ny)
            stop(gettextf("number of offsets is %d, should equal %d (number of observations)",
                          NROW(offset), ny), domain = NA)
    }
    if (is.empty.model(mt)) {
        x <- NULL
        z <- list(coefficients = if (mlm) matrix(NA_real_, 0, ncol(y)) else numeric(),
                  residuals = y, fitted.values = 0 * y, weights = w,
                  rank = 0L,
                  df.residual = if (!is.null(w)) sum(w != 0) else ny)
        if (!is.null(offset)) {
            z$fitted.values <- offset
            z$residuals <- y - offset
        }
    } else {
        x <- model.matrix(mt, mf, contrasts)
        z <- if (is.null(w))
            bqr_lm.fit(x, y, offset = offset, singular.ok = singular.ok, ...)
        else bqr_lm.wfit(x, y, w, offset = offset, singular.ok = singular.ok, ...)
    }
    class(z) <- c(if (mlm) "mlm", "lm")
    z$na.action <- attr(mf, "na.action")
    z$offset <- offset
    z$contrasts <- attr(x, "contrasts")
    z$xlevels <- .getXlevels(mt, mf)
    z$call <- cl
    z$terms <- mt
    if (model) z$model <- mf
    if (ret.x) z$x <- x
    if (ret.y) z$y <- y
    if (!qr) z$qr <- NULL
    z
}
