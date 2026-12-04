# Argument handling adapted from stats::acf() (src/library/stats/R/acf.R,
# R Core Team, GPL >= 2).

#' Fast auto- and cross-correlation via the FFT
#'
#' `bacf()` has the same interface and returns the same `"acf"` object as
#' [stats::acf()]. Base R forms every lag with a direct sum, which costs
#' `O(n * lag.max)` per pair of series; `bacf()` gets all lags at once from
#' zero-padded fast Fourier transforms, `O(n log n)`. With
#' `na.action = na.pass`, the number of usable pairs at each lag (which
#' base R uses as the divisor) is obtained the same way from the
#' missingness pattern, so missing values are handled exactly as in base R.
#'
#' Values agree with [stats::acf()] to rounding error (absolute differences
#' of order `1e-15` relative to the lag-0 value), not bit for bit.
#' `type = "partial"` is passed to [stats::pacf()], and series containing
#' `Inf` or values whose squares overflow to [stats::acf()], because the
#' FFT would spread such values over every lag.
#'
#' @inheritParams stats::acf
#' @param x A univariate or multivariate numeric time series object,
#'   numeric vector or numeric matrix, as for
#'   [stats::acf()].
#' @param path `"auto"` (default) uses the FFT when
#'   `lag.max >= .opt_num("blockqr.acf_fft_min_lag", 128)` and
#'   [stats::acf()] otherwise; `"blocked"` and `"base"` force one or the
#'   other. Defaults to `getOption("blockqr.path", "auto")`.
#' @return As for [stats::acf()].
#' @seealso [stats::acf()]
#' @examples
#' x <- arima.sim(list(ar = 0.7), 1e4)
#' a <- bacf(x, lag.max = 500, plot = FALSE)
#' all.equal(a$acf, acf(x, lag.max = 500, plot = FALSE)$acf)
#' @export
bacf <- function(x, lag.max = NULL,
                 type = c("correlation", "covariance", "partial"),
                 plot = TRUE, na.action = na.fail, demean = TRUE, ...,
                 path = getOption("blockqr.path", "auto"))
{
    type <- match.arg(type)
    path <- .check_path(path)
    m <- match.call()
    m$path <- NULL
    if (type == "partial") {
        .route(path, "bacf", "base R (stats::pacf)")
        m[[1L]] <- quote(stats::pacf)
        m$type <- NULL
        return(eval(m, parent.frame()))
    }
    to_base <- function() {
        .route(path, "bacf", "base R (stats::acf)")
        m[[1L]] <- quote(stats::acf)
        eval(m, parent.frame(2L))
    }
    if (path == "base") return(to_base())
    # Decide the auto hand-off before copying the input: the default
    # lag.max (10 * log10(n)) and any explicit lag.max below the cutoff
    # always go to acf().
    min_lag <- .opt_num("blockqr.acf_fft_min_lag", 128)
    if (path == "auto" &&
        ((is.null(lag.max) && 10 * log10(NROW(x)) < min_lag) ||
         (is.numeric(lag.max) && length(lag.max) == 1L &&
          !is.na(lag.max) && lag.max < min_lag)))
        return(to_base())
    series <- deparse1(substitute(x))
    x <- na.action(as.ts(x))
    x.freq <- frequency(x)
    x <- as.matrix(x)
    if (!is.numeric(x))
        stop("'x' must be numeric")
    sampleT <- as.integer(nrow(x))
    nser <- as.integer(ncol(x))
    if (is.na(sampleT) || is.na(nser))
        stop("'sampleT' and 'nser' must be integer")
    if (is.null(lag.max))
        lag.max <- floor(10 * (log10(sampleT) - log10(nser)))
    lag.max <- as.integer(min(lag.max, sampleT - 1L))
    if (is.na(lag.max) || lag.max < 0)
        stop("'lag.max' must be at least 0")
    if (path == "auto" && lag.max < min_lag)
        return(to_base())
    # An FFT spreads a non-finite value (or one whose square overflows)
    # over every lag, where base R's direct sums keep it local: hand off.
    # Checked before demeaning, which turns Inf into NaN.
    if (any(is.infinite(x)) || !is.finite(sum(x^2, na.rm = TRUE)))
        return(to_base())
    .route(path, "bacf", "blocked kernel (FFT)")
    if (demean)
        x <- sweep(x, 2, colMeans(x, na.rm = TRUE), check.margin = FALSE)
    lag <- matrix(1, nser, nser)
    lag[lower.tri(lag)] <- -1
    acf <- .acf_fft(x, lag.max, type == "correlation")
    lag <- outer(0:lag.max, lag / x.freq)
    acf.out <- structure(list(acf = acf, type = type, n.used = sampleT,
                              lag = lag, series = series,
                              snames = colnames(x)),
                         class = "acf")
    if (plot) {
        plot(acf.out, ...)
        invisible(acf.out)
    } else acf.out
}

# Same result as stats' C_acf: acf[lag, u, v] = sum_i x[i+lag, u] x[i, v]
# over pairs with both values present, divided by (count + lag).
.acf_fft <- function(x, nl, correlation)
{
    n <- nrow(x); ns <- ncol(x)
    storage.mode(x) <- "double"
    miss <- is.na(x)
    anyna <- any(miss)
    mm <- stats::nextn(n + nl)
    pad <- function(a) rbind(a, matrix(0, mm - n, ns))
    z <- x
    z[miss] <- 0
    Fz <- stats::mvfft(pad(z))
    if (anyna) Fm <- stats::mvfft(pad(1 * !miss))
    keep <- seq_len(nl + 1L)
    acf <- array(0, c(nl + 1L, ns, ns))
    for (v in seq_len(ns)) {
        s <- Re(stats::mvfft(Fz * Conj(Fz[, v]), inverse = TRUE))[keep, , drop = FALSE] / mm
        nu <- if (anyna)
            round(Re(stats::mvfft(Fm * Conj(Fm[, v]), inverse = TRUE))[keep, , drop = FALSE] / mm)
        else matrix(n - (keep - 1L), nl + 1L, ns)
        r <- s / (nu + (keep - 1L))
        r[nu <= 0] <- NA_real_
        acf[, , v] <- r
    }
    if (correlation) {
        if (n == 1L) {
            for (u in seq_len(ns)) acf[1L, u, u] <- 1
        } else {
            se <- sqrt(vapply(seq_len(ns), function(u) acf[1L, u, u], 0))
            for (u in seq_len(ns)) for (v in seq_len(ns)) {
                a <- acf[, u, v] / (se[u] * se[v])
                a[!is.na(a) & a > 1] <- 1
                a[!is.na(a) & a < -1] <- -1
                acf[, u, v] <- a
            }
        }
    }
    acf
}
