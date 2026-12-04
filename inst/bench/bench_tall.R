# Benchmark: tall matrices with base QR / least squares vs the blocked path,
# to locate the n/p ratio above which the blocked code stops paying off
# when the BLAS is multithreaded. Also times lm()/blm() and glm() with and
# without bqr_glm.fit at 100,000 x 200, before (blocked forced) and after
# (path = "auto" with the tall-matrix rule).
#
# Usage (BLAS thread count must be fixed before R starts):
#   Rscript inst/bench/bench_tall.R default tall-qr-default.csv
#   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript inst/bench/bench_tall.R 1 tall-qr-1.csv
# Optional third argument: "small" runs a reduced grid (for the 1-thread
# confirmation runs); "extra" runs n / p = 200-400 at 100-250 columns and
# very tall cases (n = 1e6) with 300 and 500 columns, without the models.

suppressMessages(library(blockqr))
args <- commandArgs(trailingOnly = TRUE)
label <- if (length(args) >= 1) args[1] else "default"
out <- if (length(args) >= 2) args[2] else sprintf("tall-qr-%s.csv", label)
grid <- if (length(args) >= 3) args[3] else "full"
reps <- 3L
tm <- function(f) {
    gc(FALSE)
    median(vapply(seq_len(reps), function(i) system.time(f())[["elapsed"]], 0))
}
bt <- blockqr:::.blas_threads()
cat(sprintf("[%s] BLAS threads reported: %d\n", label, bt))

cases <- expand.grid(p = c(100, 150, 200, 300, 400, 500, 1000), n = c(1e5, 3e5))
if (grid == "small")
    cases <- subset(cases, (n == 1e5 & p <= 500) | (n == 3e5 & p <= 200))
if (grid == "extra") {
    cases <- expand.grid(p = c(100, 150, 200, 250), ratio = c(200, 300, 400))
    cases <- rbind(data.frame(p = cases$p, n = cases$p * cases$ratio),
                   data.frame(p = c(250, 300, 500), n = c(1e5, 1e6, 1e6)))
}
set.seed(1)
res <- list()
add <- function(...) res[[length(res) + 1L]] <<- data.frame(..., stringsAsFactors = FALSE)
for (r in seq_len(nrow(cases))) {
    n <- cases$n[r]; p <- cases$p[r]
    x <- matrix(rnorm(n * p), n, p)
    y <- drop(x %*% rnorm(p)) + rnorm(n)
    t_qr  <- tm(function() qr(x))
    t_bqr <- tm(function() bqr(x, path = "blocked"))
    t_lm  <- tm(function() .lm.fit(x, y))
    t_blm <- tm(function() bqr_lm_fit(x, y, path = "blocked"))
    cat(sprintf("[%s] n=%g p=%4d n/p=%5.0f  qr %.3f bqr %.3f (%.2fx)  lm.fit %.3f blocked %.3f (%.2fx)  auto->%s\n",
                label, n, p, n / p, t_qr, t_bqr, t_qr / t_bqr, t_lm, t_blm,
                t_lm / t_blm, if (bqr_use_blocked(n, p)) "blocked" else "base"))
    for (m in list(c("qr_dqrdc2", t_qr), c("bqr", t_bqr),
                   c("lmfit_Cdqrls", t_lm), c("lmfit_bqr", t_blm)))
        add(threads = label, blas_threads = bt, n = n, p = p, method = m[1],
            median_sec = as.numeric(m[2]))
    rm(x, y)
}

if (grid == "extra") {
    write.csv(do.call(rbind, res), out, row.names = FALSE)
    quit(save = "no")
}
# models at the case that motivated the rule
n <- 1e5; p <- 200
X <- matrix(rnorm(n * (p - 1)), n)
d <- data.frame(y = drop(X %*% rnorm(p - 1)) + rnorm(n), X)
d$yb <- rbinom(n, 1, plogis(0.05 * d$y / sd(d$y)))
f <- reformulate(names(d)[2:p], "y"); fb <- reformulate(names(d)[2:p], "yb")
old <- options(blockqr.tall_max = Inf)   # the rule before this change
t_blm_old <- tm(function() blm(f, d))
t_glm_old <- tm(function() glm(fb, binomial, d, method = bqr_glm.fit))
options(old)
t_lm  <- tm(function() lm(f, d))
t_blm <- tm(function() blm(f, d))
t_glm <- tm(function() glm(fb, binomial, d))
t_bglm <- tm(function() glm(fb, binomial, d, method = bqr_glm.fit))
cat(sprintf("[%s] 1e5 x 200: lm %.3f  blm before %.3f (%.2fx) after %.3f (%.2fx) | glm %.3f  bqr_glm.fit before %.3f (%.2fx) after %.3f (%.2fx)\n",
            label, t_lm, t_blm_old, t_lm / t_blm_old, t_blm, t_lm / t_blm,
            t_glm, t_glm_old, t_glm / t_glm_old, t_bglm, t_glm / t_bglm))
for (m in list(c("lm", t_lm), c("blm_before", t_blm_old), c("blm_after", t_blm),
               c("glm", t_glm), c("glm_bqr_before", t_glm_old),
               c("glm_bqr_after", t_bglm)))
    add(threads = label, blas_threads = bt, n = n, p = p, method = m[1],
        median_sec = as.numeric(m[2]))
write.csv(do.call(rbind, res), out, row.names = FALSE)
