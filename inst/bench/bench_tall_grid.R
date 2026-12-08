# Benchmark: tall, narrow fits with base R against the blocked code
# (forced), over a grid of rows/columns ratios, to decide whether a
# machine needs a finite 'tall_max' in bqr_use_blocked(). Times qr(),
# the least-squares fit behind lm() and a logistic glm.fit(). Base R and
# blockqr alternate on the same data (three rounds), so that load on the
# machine falls on both alike; the minimum is the figure to compare.
#
# Usage (the BLAS thread count must be fixed before R starts):
#   Rscript inst/bench/bench_tall_grid.R all tall-grid-all.csv
#   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
#     Rscript inst/bench/bench_tall_grid.R 1 tall-grid-1.csv
# Optional third argument: the largest n * p to run (default 2e8, a
# 1.6 GB matrix).
suppressMessages(library(blockqr))
args <- commandArgs(trailingOnly = TRUE)
label <- if (length(args) >= 1) args[1] else "all"
out <- if (length(args) >= 2) args[2] else sprintf("tall-grid-%s.csv", label)
cells <- if (length(args) >= 3) as.numeric(args[3]) else 2e8
if (label == "1") options(blockqr.threads = 1L)
rounds <- 3L

loadavg <- function() tryCatch({
    if (file.exists("/proc/loadavg")) scan("/proc/loadavg", quiet = TRUE, nmax = 1)
    else as.numeric(strsplit(trimws(gsub("[{}]", "",
        system("sysctl -n vm.loadavg", intern = TRUE))), " +")[[1L]][1L])
}, error = function(e) NA_real_, warning = function(w) NA_real_)

# every case has at least 64 columns and n * p^2 >= 2e8: below either,
# path = "auto" goes to base R whatever the shape. 300 columns and more
# are never sent back for being tall (tall_p_min).
cases <- rbind(expand.grid(p = 64,  n = c(5e4, 2e5, 1e6, 3e6)),
               expand.grid(p = 100, n = c(2e4, 1e5, 3e5, 1e6, 2e6)),
               expand.grid(p = 200, n = c(2e4, 6e4, 2e5, 6e5, 1e6)))
cases <- cases[cases$n * cases$p <= cells, ]
bt <- blockqr:::.blas_threads()
cat(sprintf("[%s] BLAS threads reported: %d\n", label, bt))

set.seed(1)
res <- NULL
for (r in seq_len(nrow(cases))) {
    n <- cases$n[r]; p <- cases$p[r]
    x <- runif(n * p) - 0.5; dim(x) <- c(n, p)
    y <- rowSums(x[, 1:5]) + rnorm(n)
    yb <- as.numeric(runif(n) < plogis(rowSums(x[, 1:5])))
    tasks <- list(
        qr  = list(base = function() qr(x),
                   blockqr = function() bqr(x, path = "blocked")),
        lm  = list(base = function() .lm.fit(x, y),
                   blockqr = function() bqr_lm_fit(x, y, path = "blocked")),
        glm = list(base = function() glm.fit(x, yb, family = binomial()),
                   # no 'path' argument: the option forces the blocked code
                   blockqr = function() {
                       o <- options(blockqr.path = "blocked"); on.exit(options(o))
                       bqr_glm.fit(x, yb, family = binomial())
                   }))
    for (task in names(tasks)) {
        f <- tasks[[task]]; t <- list(base = numeric(), blockqr = numeric())
        load <- loadavg()
        for (round in seq_len(rounds))
            for (i in if (round %% 2L) c("blockqr", "base") else c("base", "blockqr")) {
                invisible(gc(FALSE))
                t[[i]] <- c(t[[i]], system.time(f[[i]]())[["elapsed"]])
            }
        res <- rbind(res, data.frame(
            threads = label, blas_threads = bt, task = task, n = n, p = p,
            ratio = n / p, base_min = min(t$base), blockqr_min = min(t$blockqr),
            speedup_min = min(t$base) / min(t$blockqr),
            base_median = median(t$base), blockqr_median = median(t$blockqr),
            load = load))
        cat(sprintf("[%s] %-3s n=%g p=%3d n/p=%6.0f  base %.3f  blockqr %.3f  (%.2fx, best runs; load %.1f)\n",
                    label, task, n, p, n / p, min(t$base), min(t$blockqr),
                    min(t$base) / min(t$blockqr), load))
        write.csv(res, out, row.names = FALSE)    # keep what is done so far
    }
    rm(x, y, yb, tasks, f)
}
