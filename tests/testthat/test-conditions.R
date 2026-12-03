# Errors and warnings raised while a blockqr function hands work to base R
# must name the same call as base R's, with blockqr's function in place of
# base R's, never blockqr's internal expressions.

call_head <- function(expr) {
    c <- tryCatch(expr, warning = identity, error = identity)
    if (inherits(c, "condition")) deparse(conditionCall(c)[[1L]]) else NA_character_
}
swap <- c(dist = "bdist", filter = "bfilter", cor = "bcor", cov = "bcov",
          scale.default = "bscale", qr.default = "bqr")

test_that("fallbacks report the same call as base R", {
    x <- matrix(c(1, 0, 1, 1, 0, 0, NA, 1), 2)
    cases <- list(
        list(quote(dist(x, method = "binary")), quote(bdist(x, method = "binary", path = "blocked"))),
        list(quote(dist(x, method = "nonsense")), quote(bdist(x, method = "nonsense", path = "blocked"))),
        list(quote(filter(1:5, 1:2, method = "recursive", init = 1:3)),
             quote(bfilter(1:5, 1:2, method = "recursive", init = 1:3))),
        list(quote(scale(matrix(1:4, 2), center = 1:3)),
             quote(bscale(matrix(1:4, 2), center = 1:3, path = "blocked"))),
        list(quote(qr(matrix(c(1, NA), 1))), quote(bqr(matrix(c(1, NA), 1), path = "blocked"))),
        list(quote(acf(c(1, NA, 3), plot = FALSE)), quote(bacf(c(1, NA, 3), plot = FALSE, path = "blocked"))),
        list(quote(cor(1:3, 1:2)), quote(bcor(1:3, 1:2, path = "blocked"))))
    for (cs in cases) {
        b <- call_head(eval(cs[[1]]))
        if (!is.na(b) && b %in% names(swap)) b <- swap[[b]]
        expect_identical(call_head(eval(cs[[2]])), b, info = deparse(cs[[1]]))
    }
})
