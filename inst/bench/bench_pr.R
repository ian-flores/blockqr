# Is a change slower? Times key cases with two installed versions of
# blockqr, alternating between them so both see the same machine noise.
#
#   Rscript inst/bench/bench_pr.R <lib of base version> <lib of new version> [reps]
#
# Prints one line per case with the median ratio new/base; cases more than
# 25% slower are reported as GitHub Actions warnings.

args <- commandArgs(trailingOnly = TRUE)
libs <- c(base = args[1L], new = args[2L])
reps <- if (length(args) >= 3L) as.integer(args[3L]) else 9L

cases <- c(
    'x <- matrix(rnorm(2e4 * 300), 2e4); f <- function() bqr(x, path = "blocked")',
    'x <- matrix(rnorm(1e4 * 300), 1e4); f <- function() bcor(x, path = "blocked")',
    'x <- matrix(rnorm(1e4 * 200), 1e4); x[sample(length(x), 2e4)] <- NA; f <- function() bcor(x, use = "pairwise", path = "blocked")',
    'x <- matrix(sample(50, 2e3 * 20, TRUE), 2e3); f <- function() bcor(x, method = "kendall", path = "blocked")',
    'x <- matrix(rnorm(2000 * 200), 2000); f <- function() bdist(x, threads = 1, path = "blocked")',
    'x <- matrix(rbinom(2000 * 100, 1, 0.3), 2000); f <- function() bdist(x, "binary", threads = 1, path = "blocked")',
    'x <- matrix(rnorm(2e4 * 300), 2e4); f <- function() bscale(x, path = "blocked")',
    'z <- rnorm(1e5); f <- function() bacf(z, 1000, plot = FALSE, path = "blocked")',
    'z <- rnorm(1e6); w <- rep(1 / 101, 101); f <- function() bfilter(z, w, threads = 1, path = "blocked")',
    'X <- cbind(1, matrix(rnorm(5e4 * 100), 5e4)); y <- rnorm(5e4); f <- function() bqr_lm.fit(X, y)')

time_case <- function(lib, code) {
    script <- tempfile(fileext = ".R")
    writeLines(c(sprintf("suppressMessages(library(blockqr, lib.loc = %s))", deparse(lib)),
                 "set.seed(1)", code, "invisible(f())",
                 "cat(system.time(f())[['elapsed']])"), script)
    o <- system2(file.path(R.home("bin"), "Rscript"), script, stdout = TRUE,
                  env = "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1")
    as.numeric(o[length(o)])
}

slower <- 0
for (code in cases) {
    t <- matrix(NA_real_, reps, 2, dimnames = list(NULL, names(libs)))
    for (r in seq_len(reps)) for (v in sample(names(libs))) t[r, v] <- time_case(libs[[v]], code)
    ratio <- median(t[, "new"]) / median(t[, "base"])
    label <- sub(".*f <- function\\(\\) ", "", code)
    cat(sprintf("%-70s base %.3fs  new %.3fs  ratio %.2f\n", substr(label, 1, 70),
                median(t[, "base"]), median(t[, "new"]), ratio))
    if (ratio > 1.25) {
        slower <- slower + 1
        cat(sprintf("::warning::%s is %.0f%% slower\n", label, 100 * (ratio - 1)))
    }
}
cat(sprintf("%d of %d cases more than 25%% slower\n", slower, length(cases)))
