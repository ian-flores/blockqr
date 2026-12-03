# Benchmark: stats::dist vs blockqr::bdist (fast path forced).
# Usage: [OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1] Rscript inst/bench/bench_dist.R <label> <threads> <out.csv>
suppressMessages(library(blockqr))
args <- commandArgs(trailingOnly = TRUE)
label <- if (length(args) >= 1) args[1] else "default"
thr <- if (length(args) >= 2) as.integer(args[2]) else 1L
out <- if (length(args) >= 3) args[3] else sprintf("dist-%s.csv", label)
tm <- function(f, reps = 3L) median(replicate(reps, system.time(f())[["elapsed"]]))
set.seed(1)
cases <- expand.grid(n = c(1000, 3000), p = c(2, 4, 8, 16, 32, 100, 500),
                     method = "euclidean", stringsAsFactors = FALSE)
cases <- rbind(cases, expand.grid(n = 3000, p = c(4, 100),
                     method = c("manhattan", "maximum", "canberra", "binary", "minkowski"),
                     stringsAsFactors = FALSE))
cases <- rbind(cases, data.frame(n = 10000, p = c(3, 50), method = "euclidean"))
cases <- rbind(cases, data.frame(n = c(3000, 3000), p = c(20, 400),
                                 method = "euclidean_na"))
res <- do.call(rbind, lapply(seq_len(nrow(cases)), function(r) {
  cs <- cases[r, ]
  x <- matrix(rnorm(cs$n * cs$p), cs$n)
  if (cs$method == "binary") x <- (x > 0.5) * 1
  if (cs$method == "euclidean_na") {             # 1% missing values
    x[sample(length(x), length(x) %/% 100)] <- NA
    cs$method <- "euclidean"; lab <- "euclidean_na"
  } else lab <- cs$method
  a <- function() dist(x, cs$method)
  b <- function(g) { options(blockqr.dist_gram_min = g)
                     bdist(x, cs$method, threads = thr, path = "blocked") }
  ta <- tm(a); td <- tm(function() b(Inf))
  tg <- if (cs$method == "euclidean") tm(function() b(0)) else NA
  err <- max(abs(as.numeric(a()) - as.numeric(b(16))) / pmax(as.numeric(a()), 1e-300), na.rm = TRUE)
  cat(sprintf("%-12s n=%-5g p=%-3g base %7.3fs  direct %7.3fs (%5.1fx)  gram %7s  max rel err %.1e\n",
      lab, cs$n, cs$p, ta, td, ta / td,
      if (is.na(tg)) "-" else sprintf("%.3fs (%4.1fx)", tg, ta / tg), err))
  data.frame(label = label, threads = thr, method = lab, n = cs$n, p = cs$p,
             base_sec = ta, direct_sec = td, gram_sec = tg, max_rel_err = err)
}))
write.csv(res, out, row.names = FALSE)
