# One rung of the row ladder: one task at one row count, in its own
# process, with the default path = "auto" (what a user gets). With impl
# "both", base R and blockqr are timed on the same data in alternating
# rounds, so that load on the machine falls on both alike; "base" or
# "blockqr" times one alone (run_ladder.sh uses that once the other has
# failed at a smaller size). Saves, for each implementation, every
# timing with its median and minimum, the load average when the process
# started, and a fingerprint of the result (values at 10,000 fixed
# positions) for the base-vs-blockqr comparison.
#
# Usage: Rscript inst/bench/bench_ladder.R <task> <rows> <impl> <threads> <outdir> [budget_sec]
#   task:    lm glm qr cor dist scale acf filter
#   impl:    both | base | blockqr
#   threads: 1 | all  (the BLAS's threads are set by the caller's
#            environment, see run_ladder.sh; this sets blockqr's own)
#   budget_sec: stop repeating once another round would pass this many
#            seconds of timing (default 1200); the first round always runs
suppressMessages(library(blockqr))
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 5:6)
    stop("usage: bench_ladder.R <task> <rows> <impl> <threads> <outdir> [budget_sec]")
task <- args[1]; n <- as.numeric(args[2]); impl <- args[3]
threads <- args[4]; outdir <- args[5]
budget <- if (length(args) == 6L) as.numeric(args[6]) else 1200
stopifnot(impl %in% c("both", "base", "blockqr"), threads %in% c("1", "all"))
if (threads == "1") options(blockqr.threads = 1L)
impls <- if (impl == "both") c("blockqr", "base") else impl

# 1-minute load average (NA where it cannot be read)
loadavg <- function() tryCatch({
    if (file.exists("/proc/loadavg")) scan("/proc/loadavg", quiet = TRUE, nmax = 1)
    else as.numeric(strsplit(trimws(gsub("[{}]", "",
        system("sysctl -n vm.loadavg", intern = TRUE))), " +")[[1L]][1L])
}, error = function(e) NA_real_, warning = function(w) NA_real_)
load0 <- loadavg()

# columns (matrix tasks), lags (acf) or filter terms (filter)
k <- c(lm = 100, glm = 100, qr = 100, cor = 100, dist = 100, scale = 10,
       acf = 1000, filter = 101)[[task]]

set.seed(1)
# filled in place: matrix(rnorm(n * k), n, k) would hold two copies
gen <- function(n, k) { x <- runif(n * k) - 0.5; dim(x) <- c(n, k); x }
f <- switch(task,
    lm = { x <- gen(n, k); y <- rowSums(x[, 1:5]) + rnorm(n)
           list(base = function() .lm.fit(x, y)$coefficients,
                blockqr = function() bqr_lm_fit(x, y)$coefficients) },
    glm = { x <- gen(n, k)
            y <- as.numeric(runif(n) < plogis(rowSums(x[, 1:5])))
            list(base = function() glm.fit(x, y, family = binomial())$coefficients,
                 blockqr = function() bqr_glm.fit(x, y, family = binomial())$coefficients) },
    qr = { x <- gen(n, k)
           list(base = function() qr(x)$qr, blockqr = function() bqr(x)$qr) },
    cor = { x <- gen(n, k)
            list(base = function() cor(x), blockqr = function() bcor(x)) },
    dist = { x <- gen(n, k)
             list(base = function() dist(x), blockqr = function() bdist(x)) },
    scale = { x <- gen(n, k)
              list(base = function() scale(x), blockqr = function() bscale(x)) },
    acf = { z <- as.numeric(stats::filter(rnorm(n), 0.7, "recursive"))
            list(base = function() acf(z, lag.max = k, plot = FALSE)$acf,
                 blockqr = function() bacf(z, lag.max = k, plot = FALSE)$acf) },
    filter = { z <- rnorm(n); w <- rep(1 / k, k)
               list(base = function() stats::filter(z, w),
                    blockqr = function() bfilter(z, w)) },
    stop("unknown task ", task))
invisible(gc())

# Round 1 runs each implementation once and keeps the fingerprint of its
# result. Later rounds alternate which goes first. A run under half a
# second is mostly noise, so those are timed in batches of about 0.3 s
# (five rounds, the single first run not counted); longer ones are run
# three times in all, the budget allowing.
r <- NULL
one <- function(i) { r <<- NULL; system.time(r <<- f[[i]]())[["elapsed"]] }
batch <- function(i, reps) {
    r <<- NULL
    system.time(for (j in seq_len(reps)) f[[i]]())[["elapsed"]] / reps
}
fingerprint <- function() {
    # sample the result in place: as.numeric() on the whole result would
    # allocate a full extra copy
    len <- length(r)
    set.seed(99)
    pos <- if (len > 1e4) sort(sample.int(len, 1e4)) else seq_len(len)
    list(len = len, sample = as.numeric(r[pos]))
}
times <- list(); fp <- list()
save <- function() for (i in impls)
    saveRDS(list(task = task, rows = n, cols = k, impl = i, threads = threads,
                 sec = stats::median(times[[i]]), sec_min = min(times[[i]]),
                 runs = length(times[[i]]), times = times[[i]], load = load0,
                 alternated = length(impls) == 2L,
                 len = fp[[i]]$len, sample = fp[[i]]$sample),
            file.path(outdir, sprintf("%s__%.0f__%s__%s.rds", task, n, i, threads)))

t_start <- proc.time()[["elapsed"]]
for (i in impls) { times[[i]] <- one(i); fp[[i]] <- fingerprint() }
r <- NULL
save()                        # a later round may hit the caller's time limit
first <- unlist(times)
short <- max(first) < 0.5
rounds <- if (short) 5L else 2L
# runs per batch: the clock is too coarse to size a batch from one run
reps <- list()
if (short) for (i in impls) {
    times[[i]] <- numeric()
    k1 <- 1L
    repeat {
        el <- batch(i, k1) * k1
        if (el >= 0.05 || k1 >= 1e6) break
        k1 <- k1 * 4L
    }
    reps[[i]] <- max(1L, ceiling(k1 * 0.3 / max(el, 0.05)))
}
for (round in seq_len(rounds)) {
    spent <- proc.time()[["elapsed"]] - t_start
    if (!short && spent + 1.2 * sum(first) > budget) break
    for (i in if (round %% 2L) rev(impls) else impls)
        times[[i]] <- c(times[[i]], if (short) batch(i, reps[[i]]) else one(i))
    r <- NULL
    save()
}
for (i in impls)
    cat(sprintf("%s rows=%.0f %s threads=%s median %.6fs min %.6fs (%d runs, load %.1f)\n",
                task, n, i, threads, stats::median(times[[i]]), min(times[[i]]),
                length(times[[i]]), load0))
