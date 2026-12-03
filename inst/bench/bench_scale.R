# One large-scale case, one implementation, one process (so peak memory is
# attributable). Saves timing and a fingerprint of the result (values at
# 10,000 fixed positions, NA count) for a later base-vs-blockqr comparison.
# Usage: Rscript inst/bench/bench_scale.R <case> <impl: base|blockqr> <outdir>
suppressMessages(library(blockqr))
args <- commandArgs(trailingOnly = TRUE)
case <- args[1]; impl <- args[2]; outdir <- args[3]
options(blockqr.path = "blocked")
thr <- parallel::detectCores()
p <- strsplit(case, "_")[[1]]           # e.g. cor_1e5_1000
kind <- p[1]; a <- as.numeric(p[2]); b <- as.numeric(p[3])
set.seed(1)
gen <- function(n, k) matrix(rnorm(n * k), n, k)
f <- switch(kind,
  cor = { x <- gen(a, b); if (impl == "base") function() cor(x) else function() bcor(x) },
  pcor = { x <- gen(a, b); x[sample(length(x), length(x) %/% 50)] <- NA
           u <- "pairwise.complete.obs"
           if (impl == "base") function() cor(x, use = u) else function() bcor(x, use = u) },
  dist = { x <- gen(a, b); if (impl == "base") function() dist(x) else function() bdist(x, threads = thr) },
  mdist = { x <- gen(a, b); if (impl == "base") function() dist(x, "manhattan")
            else function() bdist(x, "manhattan", threads = thr) },
  bdist = { x <- matrix(rbinom(a * b, 1, 0.3), a, b)
            if (impl == "base") function() dist(x, "binary")
            else function() bdist(x, "binary", threads = thr) },
  scale = { x <- gen(a, b); if (impl == "base") function() scale(x) else function() bscale(x) },
  acf = { z <- as.numeric(arima.sim(list(ar = 0.7), a))
          if (impl == "base") function() acf(z, lag.max = b, plot = FALSE)$acf
          else function() bacf(z, lag.max = b, plot = FALSE)$acf },
  filter = { z <- rnorm(a); k <- rep(1 / b, b)
             if (impl == "base") function() stats::filter(z, k)
             else function() bfilter(z, k, threads = thr) },
  qr = { x <- gen(a, b); if (impl == "base") function() qr(x)$qr else function() bqr(x)$qr },
  lm = { x <- gen(a, b); y <- drop(x[, 1:5] %*% rep(1, 5)) + rnorm(a)
         if (impl == "base") function() .lm.fit(x, y)$coefficients
         else function() bqr_lm_fit(x, y)$coefficients },
  stop("unknown case ", case))
gc()
t <- system.time(r <- f())[["elapsed"]]
# sample the result in place: as.numeric() / is.na() on the whole result
# would allocate a full extra copy and inflate the peak memory
len <- length(r)
set.seed(99)
pos <- if (len > 1e4) sort(sample.int(len, 1e4)) else seq_len(len)
smp <- as.numeric(r[pos])
saveRDS(list(case = case, impl = impl, sec = t, len = len,
             nna = sum(is.na(smp)), sample = smp),
        file.path(outdir, sprintf("%s__%s.rds", case, impl)))
cat(sprintf("%s %s %.2fs len=%.0f\n", case, impl, t, len))
