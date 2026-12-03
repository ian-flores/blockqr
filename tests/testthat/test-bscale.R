# bscale() must be *identical* to base::scale(): same values bit for bit,
# same attributes, same errors.
expect_scale_identical <- function(x, ..., info = "") {
    a <- tryCatch(scale(x, ...), error = function(e) structure(conditionMessage(e), class = "err"))
    b <- tryCatch(bscale(x, ..., path = "blocked"),
                  error = function(e) structure(conditionMessage(e), class = "err"))
    expect_identical(b, a, info = info)
}

test_that("identical to scale() for every center/scale combination", {
    set.seed(1)
    x <- matrix(rnorm(200 * 7, 5, 3), 200, 7,
                dimnames = list(paste0("r", 1:200), letters[1:7]))
    for (ce in list(TRUE, FALSE, 1:7, rnorm(7)))
        for (sc in list(TRUE, FALSE, 7:1 / 2, runif(7)))
            expect_scale_identical(x, center = ce, scale = sc,
                                   info = paste(format(ce)[1], format(sc)[1]))
})

test_that("identical with NA, NaN, Inf, constant and empty columns", {
    set.seed(2)
    x <- matrix(rnorm(100 * 6), 100, 6)
    x[sample(600, 40)] <- NA
    x[3, 2] <- NaN
    x[, 4] <- NA
    x[, 5] <- 2
    x[7, 6] <- Inf
    for (ce in list(TRUE, FALSE)) for (sc in list(TRUE, FALSE))
        expect_scale_identical(x, center = ce, scale = sc)
    expect_scale_identical(x[1, , drop = FALSE])
    expect_scale_identical(x[0, , drop = FALSE])
    expect_scale_identical(matrix(numeric(0), 5, 0))
})

test_that("identical for integer, logical, vectors and data frames", {
    xi <- matrix(sample(1:9, 60, TRUE), 20)
    for (ce in list(TRUE, FALSE)) for (sc in list(TRUE, FALSE))
        expect_scale_identical(xi, center = ce, scale = sc)
    expect_scale_identical(matrix(runif(60) > 0.5, 20))
    expect_scale_identical(rnorm(30))
    expect_scale_identical(data.frame(a = rnorm(10), b = 1:10))
})

test_that("errors match scale()", {
    x <- matrix(rnorm(20), 10)
    expect_scale_identical(x, center = 1:3)
    expect_scale_identical(x, scale = 1:3)
    expect_scale_identical(x, center = c("1", "2"))
    expect_scale_identical(matrix(letters[1:4], 2))
})

test_that("auto path agrees with scale()", {
    x <- matrix(rnorm(5e5), 1e4)
    expect_identical(bscale(x, path = "auto"), scale(x))
    expect_identical(bscale(x[1:5, ], path = "auto"), scale(x[1:5, ]))
})

test_that("bscale() keeps the input's other attributes, as scale() does", {
    # vegan::decostand() stores its parameters as attributes and scales
    x <- matrix(rnorm(60), 20, dimnames = list(paste0("r", 1:20), NULL))
    attr(x, "ropt") <- 3
    attr(x, "parameters") <- list(ropt = 3)
    for (ctr in list(TRUE, FALSE, rnorm(3)))
        for (scl in list(TRUE, FALSE, abs(rnorm(3))))
            expect_identical(bscale(x, ctr, scl, path = "blocked"), scale(x, ctr, scl))
    # an earlier "scaled:center" is overwritten in place
    y <- scale(x)
    expect_identical(bscale(y, path = "blocked"), scale(y))
    xi <- matrix(1:20, 5); attr(xi, "foo") <- "bar"
    expect_identical(bscale(xi, path = "blocked"), scale(xi))
})
