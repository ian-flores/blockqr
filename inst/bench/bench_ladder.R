# One rung of the row ladder: one task at one row count with one
# implementation, in its own process, with the default path = "auto" (what
# a user gets). Saves the time and a fingerprint of the result (values at
# 10,000 fixed positions) for a later base-vs-blockqr comparison.
#
# Usage: Rscript inst/bench/bench_ladder.R <task> <rows> <impl> <threads> <outdir>
#   task:    lm glm qr cor dist scale acf filter
#   impl:    base | blockqr
#   threads: 1 | all  (the BLAS's threads are set by the caller's
#            environment, see run_ladder.sh; this sets blockqr's own)
suppressMessages(library(blockqr))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L)
    stop("usage: bench_ladder.R <task> <rows> <impl> <threads> <outdir>")
task <- args[1]; n <- as.numeric(args[2]); impl <- args[3]
threads <- args[4]; outdir <- args[5]
stopifnot(impl %in% c("base", "blockqr"), threads %in% c("1", "all"))
if (threads == "1") options(blockqr.threads = 1L)
base <- impl == "base"

# columns (matrix tasks), lags (acf) or filter terms (filter)
k <- c(lm = 100, glm = 100, qr = 100, cor = 100, dist = 100, scale = 10,
       acf = 1000, filter = 101)[[task]]

set.seed(1)
# filled in place: matrix(rnorm(n * k), n, k) would hold two copies
gen <- function(n, k) { x <- runif(n * k) - 0.5; dim(x) <- c(n, k); x }
f <- switch(task,
    lm = { x <- gen(n, k); y <- rowSums(x[, 1:5]) + rnorm(n)
           if (base) function() .lm.fit(x, y)$coefficients
           else function() bqr_lm_fit(x, y)$coefficients },
    glm = { x <- gen(n, k)
            y <- as.numeric(runif(n) < plogis(rowSums(x[, 1:5])))
            if (base) function() glm.fit(x, y, family = binomial())$coefficients
            else function() bqr_glm.fit(x, y, family = binomial())$coefficients },
    qr = { x <- gen(n, k)
           if (base) function() qr(x)$qr else function() bqr(x)$qr },
    cor = { x <- gen(n, k)
            if (base) function() cor(x) else function() bcor(x) },
    dist = { x <- gen(n, k)
             if (base) function() dist(x) else function() bdist(x) },
    scale = { x <- gen(n, k)
              if (base) function() scale(x) else function() bscale(x) },
    acf = { z <- as.numeric(stats::filter(rnorm(n), 0.7, "recursive"))
            if (base) function() acf(z, lag.max = k, plot = FALSE)$acf
            else function() bacf(z, lag.max = k, plot = FALSE)$acf },
    filter = { z <- rnorm(n); w <- rep(1 / k, k)
               if (base) function() stats::filter(z, w)
               else function() bfilter(z, w) },
    stop("unknown task ", task))
invisible(gc())

# Long runs are timed once, medium ones three times (median), and short
# ones repeatedly for a second (mean), since one short run is mostly noise.
one <- function() system.time(r <<- f())[["elapsed"]]
r <- NULL
t1 <- one()
if (t1 >= 10) {
    sec <- t1; runs <- 1L
} else if (t1 >= 0.5) {
    sec <- stats::median(c(t1, one(), one())); runs <- 3L
} else {
    runs <- 0L
    t0 <- proc.time()[["elapsed"]]
    repeat {
        r <- f(); runs <- runs + 1L
        el <- proc.time()[["elapsed"]] - t0
        if (el >= 1 && runs >= 3L) break
    }
    sec <- el / runs
}

# sample the result in place: as.numeric() on the whole result would
# allocate a full extra copy
len <- length(r)
set.seed(99)
pos <- if (len > 1e4) sort(sample.int(len, 1e4)) else seq_len(len)
smp <- as.numeric(r[pos])
saveRDS(list(task = task, rows = n, cols = k, impl = impl, threads = threads,
             sec = sec, runs = runs, len = len, sample = smp),
        file.path(outdir, sprintf("%s__%.0f__%s__%s.rds", task, n, impl, threads)))
cat(sprintf("%s rows=%.0f %s threads=%s %.6fs (%d runs)\n", task, n, impl,
            threads, sec, runs))
