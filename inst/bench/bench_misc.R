# Benchmark: scale / acf / filter / binary dist vs base (fast path forced).
# Usage: [OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1] Rscript inst/bench/bench_misc.R <label> <threads> <out.csv>
suppressMessages(library(blockqr))
args <- commandArgs(trailingOnly = TRUE)
label <- if (length(args) >= 1) args[1] else "default"
thr <- if (length(args) >= 2) as.integer(args[2]) else 1L
out <- if (length(args) >= 3) args[3] else sprintf("misc-%s.csv", label)
tm <- function(f, reps = 3L, min_time = 0.05) {
  inner <- 1L
  repeat { t <- system.time(for (i in seq_len(inner)) f())[["elapsed"]]
           if (t >= min_time || inner >= 4096) break; inner <- inner * 4L }
  median(replicate(reps, system.time(for (i in seq_len(inner)) f())[["elapsed"]])) / inner
}
set.seed(1)
rows <- list()
add <- function(kernel, size, a, b, err) {
  ta <- tm(a); tb <- tm(b)
  cat(sprintf("%-8s %-22s base %8.4fs  new %8.4fs  %6.1fx  err %.1e\n",
              kernel, size, ta, tb, ta / tb, err))
  rows[[length(rows) + 1L]] <<- data.frame(label = label, threads = thr,
    kernel = kernel, size = size, base_sec = ta, new_sec = tb,
    speedup = ta / tb, err = err)
}
# scale
for (d in list(c(1e4, 50), c(2e4, 500), c(1e6, 5))) {
  x <- matrix(rnorm(prod(d)), d[1])
  add("scale", paste(d, collapse = "x"), function() scale(x),
      function() bscale(x, path = "blocked"),
      as.numeric(!identical(scale(x), bscale(x, path = "blocked"))))
}
# acf: lag sweep to place the FFT cutoff
z <- as.numeric(arima.sim(list(ar = 0.7), 1e5))
for (L in c(8, 16, 32, 64, 128, 1000, 5000)) {
  a <- function() acf(z, lag.max = L, plot = FALSE)
  b <- function() bacf(z, lag.max = L, plot = FALSE, path = "blocked")
  add("acf", sprintf("n=1e5 lag=%d", L), a, b, max(abs(a()$acf - b()$acf)))
}
zz <- matrix(rnorm(2e4 * 4), 2e4)
add("acf", "4 series n=2e4 lag=500",
    function() acf(zz, lag.max = 500, plot = FALSE),
    function() bacf(zz, lag.max = 500, plot = FALSE, path = "blocked"),
    max(abs(acf(zz, lag.max = 500, plot = FALSE)$acf -
            bacf(zz, lag.max = 500, plot = FALSE, path = "blocked")$acf)))
# filter
w <- rnorm(1e6)
for (nf in c(3, 13, 101, 501)) {
  k <- rep(1 / nf, nf)
  a <- function() stats::filter(w, k)
  b <- function() bfilter(w, k, threads = thr, path = "blocked")
  add("filter", sprintf("n=1e6 k=%d", nf), a, b,
      max(abs(a() - b()), na.rm = TRUE))
}
# binary dist
for (p in c(20, 100, 1000)) {
  xb <- matrix(rbinom(3000 * p, 1, 0.3), 3000)
  a <- function() dist(xb, "binary")
  b <- function() bdist(xb, "binary", threads = thr, path = "blocked")
  add("binary", sprintf("3000x%d", p), a, b,
      as.numeric(!identical(as.numeric(a()), as.numeric(b()))))
}
write.csv(do.call(rbind, rows), out, row.names = FALSE)
