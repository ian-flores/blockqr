# Model-level benchmark: lm() vs blm(), glm() vs glm(method = bqr_glm.fit)
# on a large design (n = 1e5, p ~ 200 incl. a factor and aliased terms).
# Usage: [OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1] Rscript inst/bench/bench_models.R <label> <out.csv>
suppressMessages(library(blockqr))
args <- commandArgs(trailingOnly = TRUE)
threads <- if (length(args) >= 1) args[1] else "default"
out <- if (length(args) >= 2) args[2] else sprintf("models-%s.csv", threads)
reps <- 3L
set.seed(3)
n <- 1e5; k <- 190
d <- as.data.frame(matrix(rnorm(n * k), n, k))
d$g <- factor(sample(sprintf("g%02d", 1:10), n, TRUE))
d$V100 <- d$V1 + d$V2          # aliased term
eta <- drop(as.matrix(d[, 1:10]) %*% rep(0.1, 10))
d$y <- eta + rnorm(n)
d$yb <- rbinom(n, 1, plogis(eta))
fl <- reformulate(c(sprintf("V%d", 1:k), "g"), "y")
fg <- reformulate(c(sprintf("V%d", 1:k), "g"), "yb")

tm <- function(f) median(replicate(reps, system.time(f())[["elapsed"]]))
res <- list()
a <- lm(fl, data = d); b <- blm(fl, data = d)
stopifnot(isTRUE(all.equal(coef(a), coef(b), tolerance = 1e-10)))
p <- ncol(model.matrix(a))
res[["lm"]] <- tm(function() lm(fl, data = d))
res[["blm"]] <- tm(function() blm(fl, data = d))
ga <- glm(fg, family = binomial(), data = d)
gb <- glm(fg, family = binomial(), data = d, method = bqr_glm.fit)
stopifnot(isTRUE(all.equal(coef(ga), coef(gb), tolerance = 1e-8)), ga$iter == gb$iter)
res[["glm"]] <- tm(function() glm(fg, family = binomial(), data = d))
res[["glm_bqr"]] <- tm(function() glm(fg, family = binomial(), data = d,
                                      method = bqr_glm.fit))
r <- data.frame(threads = threads, n = n, p = p, glm_iter = ga$iter,
                method = names(res), median_sec = unlist(res))
print(r, row.names = FALSE)
write.csv(r, out, row.names = FALSE)
