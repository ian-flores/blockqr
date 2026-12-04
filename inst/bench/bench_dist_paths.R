# Benchmark: euclidean bdist() direct kernel vs Gram (BLAS) path vs
# stats::dist(), over a grid of rows and columns, to set the columns where
# the Gram path is used by default.
#
# Usage:
#   Rscript inst/bench/bench_dist_paths.R 16 dist-paths-16.csv
#   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript inst/bench/bench_dist_paths.R 1 dist-paths-1.csv small
# The second argument is bdist()'s 'threads'; the BLAS keeps its own
# (default) thread count unless limited by environment variables.
# base dist() is timed once (it is the slowest and only serves as a
# reference) and skipped where n^2 p > 2e10.

suppressMessages(library(blockqr))
args <- commandArgs(trailingOnly = TRUE)
thr <- if (length(args) >= 1) as.integer(args[1]) else 16L
out <- if (length(args) >= 2) args[2] else sprintf("dist-paths-%d.csv", thr)
grid <- if (length(args) >= 3) args[3] else "full"
tm <- function(f, reps = 3L) {
    gc(FALSE)
    median(vapply(seq_len(reps), function(i) system.time(f())[["elapsed"]], 0))
}
ps <- c(4, 8, 16, 32, 64, 100, 200, 300, 500)
cases <- expand.grid(p = ps, n = c(5000, 10000, 20000))
if (grid == "small")
    cases <- expand.grid(p = c(4, 16, 64, 200, 500), n = 10000)
bt <- blockqr:::.blas_threads()
set.seed(1)
res <- do.call(rbind, lapply(seq_len(nrow(cases)), function(r) {
    n <- cases$n[r]; p <- cases$p[r]
    x <- matrix(rnorm(n * p), n)
    b <- function(g) {
        old <- options(blockqr.dist_gram_min = g)
        on.exit(options(old))
        bdist(x, threads = thr, path = "blocked")
    }
    td <- tm(function() b(Inf))
    tg <- tm(function() b(2))
    ta <- if (as.double(n) * n * p <= 2e10) tm(function() dist(x), 1L) else NA
    cat(sprintf("thr=%-2d n=%-5g p=%-3g base %8.3f  direct %7.3f  gram %7.3f  gram/direct %.2f\n",
                thr, n, p, ta, td, tg, tg / td))
    data.frame(threads = thr, blas_threads = bt, n = n, p = p,
               base_sec = ta, direct_sec = td, gram_sec = tg)
}))
write.csv(res, out, row.names = FALSE)
