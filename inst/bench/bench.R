# Benchmark: base::qr (dqrdc2) vs bqr (blocked) vs qr(LAPACK=TRUE)
# (dgeqp3), and .lm.fit (Cdqrls) vs bqr_lm_fit.
#
# Usage (thread count must be fixed before R starts, so run once per
# setting). NOTE: Homebrew's OpenBLAS is built with OpenMP and ignores
# OPENBLAS_NUM_THREADS; OMP_NUM_THREADS is what limits it:
#   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript inst/bench/bench.R 1 out1.csv
#   Rscript inst/bench/bench.R default outN.csv
# then inst/bench/summarize.R combines the CSVs into results.csv and
# RESULTS.md.

suppressMessages(library(blockqr))
args <- commandArgs(trailingOnly = TRUE)
threads <- if (length(args) >= 1) args[1] else "default"
out <- if (length(args) >= 2) args[2] else sprintf("bench-%s.csv", threads)
reps <- 3L
min_time <- 0.2 # seconds: inner-loop small cases until each rep >= this

# median elapsed time over 'reps' repetitions; each repetition runs the
# expression 'inner' times, where inner is calibrated so that one
# repetition lasts at least min_time
time_it <- function(f) {
    gc(FALSE)
    t1 <- system.time(f())[["elapsed"]]
    if (t1 >= min_time) {
        # slow case: the first run counts as one of the repetitions
        ts <- c(t1, vapply(seq_len(reps - 1L), function(r)
            system.time(f())[["elapsed"]], 0))
        return(median(ts))
    }
    inner <- as.integer(ceiling(min_time / max(t1, 1e-4)))
    ts <- numeric(reps)
    for (r in seq_len(reps)) {
        ts[r] <- system.time(for (i in seq_len(inner)) f())[["elapsed"]] / inner
    }
    median(ts)
}

ns <- c(1e3, 1e4, 1e5)
ps <- c(10, 50, 200, 500, 1000)
set.seed(1)
res <- list()
add <- function(...) res[[length(res) + 1L]] <<- data.frame(..., stringsAsFactors = FALSE)

for (design in c("random", "aliased")) for (n in ns) for (p in ps) {
    if (n < p) next
    if (design == "aliased" && !(n == 1e4 && p %in% c(50, 200, 500))) next
    x <- matrix(rnorm(n * p), n, p)
    if (design == "aliased") {
        # 5% of columns exact linear combinations, spread over the matrix
        al <- round(seq(3, p, length.out = max(1, round(0.05 * p))))
        for (j in al) x[, j] <- x[, j - 1] - 0.5 * x[, j - 2]
    }
    y <- drop(x %*% rnorm(p)) + rnorm(n)
    ref <- qr(x)
    for (nb in c(16L, 32L, 64L)) {
        b <- bqr(x, nb = nb, path = "blocked")
        stopifnot(identical(b$rank, ref$rank), identical(b$pivot, ref$pivot))
    }
    cat(sprintf("[%s] %s n=%g p=%d rank=%d\n", threads, design, n, p, ref$rank))
    meth <- list(
        "qr_dqrdc2" = function() qr(x),
        "bqr_nb16" = function() bqr(x, nb = 16L, path = "blocked"),
        "bqr_nb32" = function() bqr(x, nb = 32L, path = "blocked"),
        "bqr_nb64" = function() bqr(x, nb = 64L, path = "blocked"),
        "qr_dgeqp3" = function() qr(x, LAPACK = TRUE),
        "lmfit_Cdqrls" = function() .lm.fit(x, y),
        "lmfit_bqr_nb32" = function() bqr_lm_fit(x, y, nb = 32L, path = "blocked")
    )
    tbase <- NA_real_
    for (m in names(meth)) {
        # .lm.fit is dqrdc2 + dqrsl: skip it where dqrdc2 alone is > 30 s
        # (time budget); it is reported as NA
        t <- if (m == "lmfit_Cdqrls" && isTRUE(tbase > 30)) NA_real_
             else time_it(meth[[m]])
        if (m == "qr_dqrdc2") tbase <- t
        add(threads = threads, design = design, n = n, p = p, method = m,
            median_sec = t)
        cat(sprintf("   %-16s %10.5f s\n", m, t))
    }
}
res <- do.call(rbind, res)
write.csv(res, out, row.names = FALSE)
cat("wrote", out, "\n")
