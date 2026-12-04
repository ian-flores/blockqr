# Argument handling adapted from base::scale.default()
# (src/library/base/R/scale.R, R Core Team, GPL >= 2).

#' Fast centering and scaling of matrix columns
#'
#' `bscale()` has the same interface and returns *exactly* the same result
#' as [base::scale()] (bit for bit, with the same `"scaled:center"` and
#' `"scaled:scale"` attributes): column means with `na.rm = TRUE`, root mean
#' squares over the non-missing values with divisor `max(1, n - 1)`. It does
#' each column in one pass in C instead of building the temporary matrices
#' of [sweep()] and [apply()].
#'
#' @inheritParams base::scale
#' @param path `"auto"` (default) uses the C kernel for matrices with at
#'   least `getOption("blockqr.scale_min", 1e4)` entries and [base::scale()]
#'   otherwise; `"blocked"` and `"base"` force one or the other. Defaults
#'   to `getOption("blockqr.path", "auto")`. Complex and other non-numeric
#'   input always goes to [base::scale()].
#' @return As for [base::scale()].
#' @seealso [base::scale()]
#' @examples
#' x <- matrix(rnorm(2e4), 1e3)
#' identical(bscale(x), scale(x))
#' @export
bscale <- function(x, center = TRUE, scale = TRUE,
                   path = getOption("blockqr.path", "auto"))
{
    path <- .check_path(path)
    x <- as.matrix(x)
    nc <- ncol(x)
    if (path == "base" || nc == 0L ||
        !(is.double(x) || is.integer(x) || is.logical(x)) ||
        (path == "auto" && length(x) < .opt_num("blockqr.scale_min", 1e4))) {
        .route(path, "bscale", "base R (base::scale)")
        return(base::scale(x, center = center, scale = scale))
    }
    .route(path, "bscale", "blocked kernel")
    cen <- NULL
    if (is.logical(center)) {
        if (center) {
            center <- colMeans(x, na.rm = TRUE)
            cen <- center
        }
    } else {
        if (!is.numeric(center)) center <- as.numeric(center)
        if (length(center) == nc) cen <- as.double(center)
        else stop("length of 'center' must equal the number of columns of 'x'")
    }
    sc <- NULL
    doscale <- FALSE
    if (is.logical(scale)) {
        if (scale) doscale <- TRUE
    } else {
        if (!is.numeric(scale)) scale <- as.numeric(scale)
        if (length(scale) == nc) sc <- as.double(scale)
        else stop("length of 'scale' must equal the number of columns of 'x'")
    }
    if (is.null(cen) && is.null(sc) && !doscale) return(x)
    dn <- dimnames(x)
    if (!is.double(x)) storage.mode(x) <- "double"
    r <- .Call(C_bscale, x, cen, sc, doscale)
    # base R's arithmetic keeps all of x's attributes, in order
    attributes(r[[1L]]) <- attributes(x)
    x <- r[[1L]]
    if (doscale) {
        scale <- r[[2L]]
        names(scale) <- dn[[2L]]
    }
    if (is.numeric(center)) attr(x, "scaled:center") <- center
    if (is.numeric(scale)) attr(x, "scaled:scale") <- scale
    x
}
