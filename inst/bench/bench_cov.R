# Benchmark: stats::cor/cov vs blockqr::bcor/bcov (BLAS kernel forced).
# Usage: [OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1] Rscript inst/bench/bench_cov.R <label> <out.csv>
suppressMessages(library(blockqr))
args <- commandArgs(trailingOnly = TRUE)
threads <- if (length(args) >= 1) args[1] else "default"
out <- if (length(args) >= 2) args[2] else sprintf("cov-%s.csv", threads)
tm <- function(f, reps = 3L, min_time = 0.1) {
  inner <- 1L
  repeat { t <- system.time(for (i in seq_len(inner)) f())[["elapsed"]]
           if (t >= min_time || inner >= 1e4) break; inner <- inner * 4L }
  median(replicate(reps, system.time(for (i in seq_len(inner)) f())[["elapsed"]])) / inner
}
set.seed(1)
cases <- list()
for (n in c(1e3, 1e4, 1e5)) for (p in c(5, 10, 25, 50, 100, 500)) {
  if (n * p > 2e7) next
  cases[[length(cases) + 1]] <- list(kernel = "cor", n = n, p = p, use = "everything")
}
cases <- c(cases, list(
  list(kernel = "cov", n = 2e4, p = 500, use = "everything"),
  list(kernel = "cor_xy", n = 2e4, p = 500, use = "everything"),
  list(kernel = "cor", n = 2e4, p = 500, use = "complete.obs"),
  list(kernel = "cor", n = 5e3, p = 300, use = "pairwise.complete.obs"),
  list(kernel = "cor", n = 2e4, p = 500, use = "pairwise.complete.obs"),
  list(kernel = "spearman", n = 2e4, p = 200, use = "everything"),
  list(kernel = "spearman", n = 5e3, p = 100, use = "pairwise.complete.obs"),
  list(kernel = "kendall", n = 1e3, p = 20, use = "everything"),
  list(kernel = "kendall", n = 1e4, p = 10, use = "everything")))
res <- do.call(rbind, lapply(cases, function(cs) {
  x <- matrix(rnorm(cs$n * cs$p), cs$n)
  if (cs$use == "complete.obs") x[sample(cs$n, 0.05 * cs$n), 1] <- NA
  if (cs$use == "pairwise.complete.obs") x[sample(length(x), 0.02 * length(x))] <- NA
  y <- if (cs$kernel == "cor_xy") matrix(rnorm(cs$n * 200), cs$n) else NULL
  f <- switch(cs$kernel, cov = list(cov, bcov), list(cor, bcor))
  m <- if (cs$kernel %in% c("spearman", "kendall")) cs$kernel else "pearson"
  a <- function() f[[1]](x, y, use = cs$use, method = m)
  b <- function() f[[2]](x, y, use = cs$use, method = m, path = "blocked")
  err <- max(abs(a() - b()), na.rm = TRUE)
  tb <- tm(a); tk <- tm(b)
  cat(sprintf("%-9s %-22s n=%-6g p=%-4g base %8.4fs  bcor %8.4fs  %6.1fx  err %.1e\n",
              cs$kernel, cs$use, cs$n, cs$p, tb, tk, tb / tk, err))
  data.frame(threads = threads, kernel = cs$kernel, use = cs$use, n = cs$n,
             p = cs$p, base_sec = tb, blas_sec = tk, speedup = tb / tk, max_abs_err = err)
}))
write.csv(res, out, row.names = FALSE)
