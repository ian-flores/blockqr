# How much do the timings vary from run to run?
#
#   Rscript inst/bench/bench_variance.R <out.csv> [reps]
#
# Times the key cases of the benchmarks article 'reps' times each (default
# 15), alternating base R and blockqr so slow periods on the machine hit
# both, and records every single timing. Summarized by summarize_variance()
# in the benchmarks article: median, interquartile range and the spread of
# the per-repetition speedup.

suppressMessages(library(blockqr))
args <- commandArgs(trailingOnly = TRUE)
out <- args[1L]
reps <- if (length(args) >= 2L) as.integer(args[2L]) else 15L
set.seed(1)

X1 <- matrix(rnorm(1e5 * 1000), 1e5)
X2 <- cbind(1, matrix(rnorm(1e5 * 199), 1e5)); y2 <- rnorm(1e5)
yg <- rbinom(1e5, 1, plogis(X2 %*% rnorm(200, sd = 0.05)))
xc <- matrix(rnorm(1e4 * 500), 1e4)
xp <- matrix(rnorm(2e4 * 500), 2e4); xp[sample(length(xp), 0.02 * length(xp))] <- NA
xd <- matrix(rnorm(3000 * 500), 3000)
xb <- matrix(rbinom(3000 * 100, 1, 0.3), 3000)
xs <- matrix(rnorm(2e4 * 500), 2e4)
za <- as.numeric(arima.sim(list(ar = 0.7), 1e5))
zf <- rnorm(1e6); ff <- rep(1 / 101, 101)

cases <- list(
    "qr(), 100,000 x 1,000"         = list(function() qr(X1), function() bqr(X1)),
    "lm(), 100,000 x 200"           = list(function() stats::lm.fit(X2, y2), function() bqr_lm.fit(X2, y2)),
    "glm() logistic, 100,000 x 200" = list(function() stats::glm.fit(X2, yg, family = binomial()),
                                           function() bqr_glm.fit(X2, yg, family = binomial())),
    "cor(), 10,000 x 500"           = list(function() cor(xc), function() bcor(xc)),
    "cor(pairwise), 20,000 x 500"   = list(function() cor(xp, use = "pairwise"),
                                           function() bcor(xp, use = "pairwise")),
    "dist(), 3,000 x 500"           = list(function() dist(xd), function() bdist(xd)),
    "dist(binary), 3,000 x 100"     = list(function() dist(xb, "binary"), function() bdist(xb, "binary")),
    "scale(), 20,000 x 500"         = list(function() scale(xs), function() bscale(xs)),
    "acf(), n = 100,000, 1,000 lags" = list(function() acf(za, 1000, plot = FALSE),
                                            function() bacf(za, 1000, plot = FALSE)),
    "filter(), n = 1,000,000, 101 terms" = list(function() stats::filter(zf, ff),
                                                function() bfilter(zf, ff)))

rows <- list()
for (nm in names(cases)) {
    f <- cases[[nm]]
    f[[1]](); f[[2]]()  # warm up
    for (r in seq_len(reps)) {
        tb <- system.time(f[[1]]())[["elapsed"]]
        tk <- system.time(f[[2]]())[["elapsed"]]
        rows[[length(rows) + 1L]] <- data.frame(case = nm, rep = r, base_sec = tb, blockqr_sec = tk)
    }
    d <- do.call(rbind, rows[vapply(rows, function(z) z$case == nm, NA)])
    sp <- d$base_sec / d$blockqr_sec
    cat(sprintf("%-36s base %7.3fs (IQR %5.1f%%)  blockqr %7.3fs (IQR %5.1f%%)  speedup %5.1fx [%5.1f, %5.1f]\n",
                nm, median(d$base_sec), 100 * IQR(d$base_sec) / median(d$base_sec),
                median(d$blockqr_sec), 100 * IQR(d$blockqr_sec) / median(d$blockqr_sec),
                median(sp), min(sp), max(sp)))
}
res <- do.call(rbind, rows)
if (!is.na(out)) write.csv(res, out, row.names = FALSE)
