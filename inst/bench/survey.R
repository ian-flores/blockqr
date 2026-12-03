# Survey: which base-R numeric kernels leave large speedups on the table?
#
# For each candidate, times the base-R function against a quick prototype
# rewrite (mostly level-3 BLAS or FFT) and records the accuracy gap on both
# benign data and a numerically hostile variant (large column offsets or
# near-duplicate rows). Prototypes are throwaway: they show how much speed is
# available, not finished implementations.
#
# Usage (thread count must be fixed before R starts):
#   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript inst/bench/survey.R 1 survey-1.csv
#   Rscript inst/bench/survey.R default survey-default.csv

suppressMessages(library(blockqr))
args <- commandArgs(trailingOnly = TRUE)
threads <- if (length(args) >= 1) args[1] else "default"
out <- if (length(args) >= 2) args[2] else sprintf("survey-%s.csv", threads)
reps <- 3L

tm <- function(f) median(replicate(reps, system.time(f())[["elapsed"]]))
relerr <- function(a, b) {
  a <- as.numeric(a); b <- as.numeric(b)
  ok <- is.finite(a) & is.finite(b)
  if (!identical(is.na(a), is.na(b))) return(Inf)
  max(abs(a[ok] - b[ok]) / pmax(abs(a[ok]), 1e-300))
}
abserr <- function(a, b) max(abs(as.numeric(a) - as.numeric(b)), na.rm = TRUE)

# ---- prototypes -----------------------------------------------------------

p_cov <- function(x) {
  xc <- x - rep(colMeans(x), each = nrow(x))
  crossprod(xc) / (nrow(x) - 1)
}
p_cor <- function(x) {
  xc <- x - rep(colMeans(x), each = nrow(x))
  s <- sqrt(colSums(xc^2))
  r <- crossprod(xc) / tcrossprod(s)
  diag(r) <- 1
  r
}
p_cor_xy <- function(x, y) {
  xc <- x - rep(colMeans(x), each = nrow(x))
  yc <- y - rep(colMeans(y), each = nrow(y))
  crossprod(xc, yc) / tcrossprod(sqrt(colSums(xc^2)), sqrt(colSums(yc^2)))
}
p_cor_spearman <- function(x) p_cor(apply(x, 2, rank))
# pairwise-complete: shift by column means (cor is shift-invariant) to tame
# cancellation, then build every pairwise sum from a handful of gemms.
p_cor_pairwise <- function(x) {
  x <- x - rep(colMeans(x, na.rm = TRUE), each = nrow(x))
  m <- !is.na(x); storage.mode(m) <- "double"
  z <- x; z[is.na(z)] <- 0
  nn <- crossprod(m)
  sx <- crossprod(z, m)            # sx[i,j] = sum x_i over rows with x_i, x_j
  sxx <- crossprod(z^2, m)
  sxy <- crossprod(z)
  num <- sxy - sx * t(sx) / nn
  vx <- sxx - sx^2 / nn
  r <- num / sqrt(vx * t(vx))
  diag(r) <- 1
  r
}
p_dist <- function(x) {
  g <- tcrossprod(x); s <- diag(g)
  d <- sqrt(pmax(outer(s, s, "+") - 2 * g, 0))
  as.dist(d)
}
p_scale <- function(x) {
  n <- nrow(x)
  xc <- x - rep(colMeans(x), each = n)
  xc / rep(sqrt(colSums(xc^2) / (n - 1)), each = n)
}
p_acf <- function(x, lag.max) {
  n <- length(x); x <- x - mean(x)
  m <- nextn(2 * n)
  f <- fft(c(x, numeric(m - n)))
  a <- Re(fft(Mod(f)^2, inverse = TRUE))[seq_len(lag.max + 1)] / m / n
  a / a[1]
}
p_filter <- function(x, k) {        # sides = 2 convolution filter, odd length
  n <- length(x); L <- length(k); o <- (L - 1) %/% 2
  m <- nextn(n + L)
  y <- Re(fft(fft(c(x, numeric(m - n))) * fft(c(k, numeric(m - L))),
              inverse = TRUE)) / m
  r <- y[seq_len(n) + o]
  r[c(seq_len(o), n - seq_len(o) + 1)] <- NA
  r
}
p_cancor <- function(x, y) {         # stats::cancor with qr() -> bqr()
  nr <- nrow(x)
  x <- x - rep(colMeans(x), each = nr); y <- y - rep(colMeans(y), each = nr)
  qx <- bqr(x); qy <- bqr(y)
  dx <- qx$rank; dy <- qy$rank
  z <- svd(qr.qty(qx, qr.qy(qy, diag(1, nr, dy)))[1L:dx, , drop = FALSE],
           dx, dy)
  z$d
}

# ---- data -----------------------------------------------------------------

set.seed(42)
X <- matrix(rnorm(2e4 * 500), 2e4)                  # n = 20000, p = 500
Xoff <- X + rep(1e6 * runif(500), each = nrow(X))   # large column means
Y <- matrix(rnorm(2e4 * 200), 2e4)
Xna <- X; Xna[sample(length(X), 0.05 * length(X))] <- NA
Xna_s <- Xna[1:5000, 1:300]
Xs <- X[1:3000, ]
Xdup <- Xs; Xdup[2:3000, ] <- Xdup[1, ] + 1e-6 * Xs[2:3000, ] # near-duplicates
Xdup <- Xdup + 1e3
z <- as.numeric(arima.sim(list(ar = 0.7), 1e6))
kern <- rep(1 / 501, 501)
Cx <- X[, 1:300]; Cy <- Y[, 1:150]
S <- cov(X); ctr <- colMeans(X)

# ---- candidates -----------------------------------------------------------
# name, base call, prototype call, hostile-data accuracy check

cands <- list(
  cov = list(function() cov(X), function() p_cov(X),
             function() relerr(cov(Xoff), p_cov(Xoff))),
  cor = list(function() cor(X), function() p_cor(X),
             function() abserr(cor(Xoff), p_cor(Xoff))),
  cor_xy = list(function() cor(X, Y), function() p_cor_xy(X, Y),
                function() abserr(cor(Xoff[, 1:50], Y), p_cor_xy(Xoff[, 1:50], Y))),
  cor_spearman = list(function() cor(X[, 1:200], method = "spearman"),
                      function() p_cor_spearman(X[, 1:200]),
                      function() abserr(cor(X[, 1:200], method = "spearman"),
                                        p_cor_spearman(X[, 1:200]))),
  cor_pairwise = list(function() cor(Xna_s, use = "pairwise.complete.obs"),
                      function() p_cor_pairwise(Xna_s),
                      function() {
                        h <- Xna_s + rep(1e6 * runif(300), each = 5000)
                        abserr(cor(h, use = "pairwise.complete.obs"), p_cor_pairwise(h))
                      }),
  dist = list(function() dist(Xs), function() p_dist(Xs),
              function() relerr(dist(Xdup), p_dist(Xdup))),
  scale = list(function() scale(X), function() p_scale(X),
               function() relerr(scale(Xoff), p_scale(Xoff))),
  acf = list(function() acf(z, lag.max = 1000, plot = FALSE)$acf,
             function() p_acf(z, 1000),
             function() abserr(acf(z + 1e6, lag.max = 1000, plot = FALSE)$acf,
                               p_acf(z + 1e6, 1000))),
  filter = list(function() stats::filter(z, kern), function() p_filter(z, kern),
                function() abserr(stats::filter(z, kern), p_filter(z, kern))),
  cancor = list(function() cancor(Cx, Cy)$cor, function() p_cancor(Cx, Cy),
                function() abserr(cancor(Cx, Cy)$cor, p_cancor(Cx, Cy))),
  # controls: base already uses BLAS here, expect ~1x
  mahalanobis = list(function() mahalanobis(X, ctr, S),
                     function() rowSums((X - rep(ctr, each = nrow(X))) %*%
                                          solve(S) * (X - rep(ctr, each = nrow(X)))),
                     function() 0),
  rowsum = list(function() rowsum(X, rep_len(1:100, nrow(X))),
                function() {
                  g <- rep_len(1:100, nrow(X))
                  crossprod(outer(g, 1:100, "==") * 1, X)
                },
                function() 0)
)

res <- do.call(rbind, lapply(names(cands), function(nm) {
  c <- cands[[nm]]
  b <- tm(c[[1]]); p <- tm(c[[2]])
  e_benign <- abserr(c[[1]](), c[[2]]())
  e_hostile <- tryCatch(c[[3]](), error = function(e) NA_real_)
  cat(sprintf("%-13s base %7.3fs  proto %7.3fs  %6.1fx  err %.1e / hostile %.1e\n",
              nm, b, p, b / p, e_benign, e_hostile))
  data.frame(threads = threads, kernel = nm, base_sec = b, proto_sec = p,
             speedup = b / p, err_benign = e_benign, err_hostile = e_hostile)
}))
write.csv(res, out, row.names = FALSE)
