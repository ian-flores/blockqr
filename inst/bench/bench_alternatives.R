# How does blockqr compare with other fast packages?
#
#   Rscript inst/bench/bench_alternatives.R <out.csv>
#
# For each task, times base R, blockqr and the other packages that do it
# (each at its default threading, as a user would call it), and measures
# how far each result is from base R's: the largest absolute difference
# relative to the largest base R value, or "differs" when the shape, NA
# pattern or rank decisions differ. Packages that are not installed are
# skipped.

suppressMessages(library(blockqr))
out <- commandArgs(trailingOnly = TRUE)[1L]
have <- function(p) requireNamespace(p, quietly = TRUE)
tm <- function(f, reps = 5L) {
    f()  # warm up
    median(replicate(reps, system.time(f())[["elapsed"]]))
}
rel <- function(a, b) {
    a <- unname(as.numeric(a)); b <- unname(as.numeric(b))
    if (length(a) != length(b)) return(NA_real_)
    if (!identical(is.na(a), is.na(b))) return(Inf)
    ok <- !is.na(a)
    max(abs(a[ok] - b[ok])) / max(abs(a[ok]))
}
rows <- list()
bench <- function(task, impl, f, ref) {
    if (nzchar(Sys.getenv("BENCH_ONLY")) && !grepl(Sys.getenv("BENCH_ONLY"), task)) return(invisible())
    v <- tryCatch(f(), error = function(e) e)
    if (inherits(v, "error")) {
        cat(sprintf("%-34s %-26s error: %s\n", task, impl, conditionMessage(v)))
        rows[[length(rows) + 1L]] <<- data.frame(task = task, impl = impl, sec = NA,
                                                 diff = NA, note = conditionMessage(v))
        return(invisible())
    }
    d <- if (is.function(ref)) ref(v) else rel(ref, v)
    s <- tm(f)
    cat(sprintf("%-34s %-26s %8.3fs  diff %s\n", task, impl, s, format(d, digits = 2)))
    rows[[length(rows) + 1L]] <<- data.frame(task = task, impl = impl, sec = s, diff = d, note = "")
}

only <- Sys.getenv("BENCH_ONLY")  # regex on task names, to rerun some
set.seed(1)

## correlation, complete data
x <- matrix(rnorm(1e4 * 500), 1e4)
task <- "cor(), 10,000 x 500"
r0 <- cor(x)
bench(task, "base R", function() cor(x), r0)
bench(task, "blockqr::bcor", function() bcor(x), r0)
if (have("Rfast")) bench(task, "Rfast::cora", function() Rfast::cora(x), r0)
if (have("coop")) bench(task, "coop::pcor", function() coop::pcor(x), r0)
if (have("WGCNA")) bench(task, "WGCNA::cor", function() WGCNA::cor(x), r0)

## correlation, pairwise-complete
xn <- matrix(rnorm(2e4 * 300), 2e4); xn[sample(length(xn), 0.02 * length(xn))] <- NA
task <- "cor(pairwise), 20,000 x 300"
r0 <- cor(xn, use = "pairwise.complete.obs")
bench(task, "base R", function() cor(xn, use = "pairwise.complete.obs"), r0)
bench(task, "blockqr::bcor", function() bcor(xn, use = "pairwise.complete.obs"), r0)
if (have("coop")) bench(task, "coop::pcor(use = pairwise)",
                        function() coop::pcor(xn, use = "pairwise.complete.obs"), r0)
if (have("WGCNA")) bench(task, "WGCNA::cor(use = pairwise)",
                         function() WGCNA::cor(xn, use = "pairwise.complete.obs"), r0)

## Spearman
task <- "cor(spearman), 20,000 x 200"
xs <- x[1:2e4 %% 1e4 + 1, 1:200]
r0 <- cor(xs, method = "spearman")
bench(task, "base R", function() cor(xs, method = "spearman"), r0)
bench(task, "blockqr::bcor", function() bcor(xs, method = "spearman"), r0)
if (have("Rfast")) bench(task, "Rfast::cora(colRanks)",
                         function() Rfast::cora(Rfast::colRanks(xs)), r0)

## euclidean distances
xd <- matrix(rnorm(3000 * 500), 3000)
task <- "dist(), 3,000 x 500"
d0 <- dist(xd)
bench(task, "base R", function() dist(xd), d0)
bench(task, "blockqr::bdist", function() bdist(xd), d0)
if (have("parallelDist")) bench(task, "parallelDist::parDist", function() parallelDist::parDist(xd), d0)
if (have("Rfast")) bench(task, "Rfast::Dist", function() Rfast::Dist(xd), as.matrix(d0))

## distances with missing values
xdn <- xd[, 1:100]; xdn[sample(length(xdn), 0.05 * length(xdn))] <- NA
task <- "dist(), 3,000 x 100, 5% NA"
d0 <- dist(xdn)
bench(task, "base R", function() dist(xdn), d0)
bench(task, "blockqr::bdist", function() bdist(xdn), d0)
if (have("parallelDist")) bench(task, "parallelDist::parDist", function() parallelDist::parDist(xdn), d0)

## binary distances
xb <- matrix(rbinom(3000 * 100, 1, 0.3), 3000)
task <- "dist(binary), 3,000 x 100"
d0 <- dist(xb, "binary")
bench(task, "base R", function() dist(xb, "binary"), d0)
bench(task, "blockqr::bdist", function() bdist(xb, "binary"), d0)
if (have("parallelDist")) bench(task, "parallelDist::parDist", function() parallelDist::parDist(xb, "binary"), d0)

## least squares, full rank and rank-deficient
X <- cbind(1, matrix(rnorm(1e5 * 199), 1e5)); y <- rnorm(1e5)
Xd <- cbind(X[, 1:150], X[, 2] + X[, 3], X[, 151:200])  # one aliased column
for (k in 1:2) {
    XX <- if (k == 1) X else Xd
    task <- if (k == 1) "lm.fit, 100,000 x 200" else "lm.fit, 100,000 x 201, rank-deficient"
    c0 <- unname(stats::lm.fit(XX, y)$coefficients)
    # Inf: a different column dropped as aliased
    same_coef <- function(cf) {
        cf <- as.numeric(cf)
        if (length(cf) != length(c0)) return(NA_real_)
        if (!identical(is.na(cf), is.na(c0))) return(Inf)
        rel(c0, cf)
    }
    bench(task, "base R", function() stats::lm.fit(XX, y)$coefficients, same_coef)
    bench(task, "blockqr::bqr_lm.fit", function() bqr_lm.fit(XX, y)$coefficients, same_coef)
    if (have("RcppEigen")) bench(task, "RcppEigen::fastLmPure(QR)",
                                 function() RcppEigen::fastLmPure(XX, y, method = 0L)$coefficients,
                                 same_coef)
    if (have("Rfast")) bench(task, "Rfast::lmfit", function() Rfast::lmfit(XX, y)$be, same_coef)
    if (have("speedglm")) bench(task, "speedglm::speedlm.fit",
                                function() speedglm::speedlm.fit(y, XX, intercept = FALSE)$coefficients,
                                same_coef)
}

## logistic regression
Xg <- X[1:5e4, 1:100]; yg <- rbinom(5e4, 1, plogis(Xg %*% rnorm(100, sd = 0.1)))
task <- "glm.fit logistic, 50,000 x 100"
c0 <- stats::glm.fit(Xg, yg, family = binomial())$coefficients
bench(task, "base R", function() stats::glm.fit(Xg, yg, family = binomial())$coefficients, c0)
bench(task, "blockqr::bqr_glm.fit", function() bqr_glm.fit(Xg, yg, family = binomial())$coefficients, c0)
if (have("fastglm")) bench(task, "fastglm::fastglm",
                           function() fastglm::fastglm(Xg, yg, family = binomial())$coefficients, c0)
if (have("speedglm")) bench(task, "speedglm::speedglm.wfit",
                            function() speedglm::speedglm.wfit(yg, Xg, family = binomial(),
                                                               intercept = FALSE)$coefficients, c0)

## standardizing
task <- "scale(), 20,000 x 500"
xs2 <- matrix(rnorm(2e4 * 500), 2e4)
s0 <- scale(xs2)
bench(task, "base R", function() scale(xs2), s0)
bench(task, "blockqr::bscale", function() bscale(xs2), s0)
if (have("Rfast")) bench(task, "Rfast::standardise", function() Rfast::standardise(xs2), s0)

res <- do.call(rbind, rows)
res$speedup <- ave(res$sec, res$task, FUN = function(s) s[1] / s)
if (!is.na(out)) write.csv(res, out, row.names = FALSE)
