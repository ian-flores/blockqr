# Blocked QR / least squares vs base R near the automatic cutoff, for
# comparing BLAS libraries (results in RESULTS.md, "Reference BLAS").
# Run in a Debian/Ubuntu container with libblas3 and OpenBLAS installed:
#   OUT=qr-openblas.csv OPENBLAS_NUM_THREADS=1 Rscript bench_refblas.R
#   update-alternatives --set libblas.so.3-<arch> /usr/lib/<arch>/blas/libblas.so.3
#   update-alternatives --set liblapack.so.3-<arch> /usr/lib/<arch>/lapack/liblapack.so.3
#   OUT=qr-reference.csv Rscript bench_refblas.R
library(blockqr); set.seed(1)
cat(sessionInfo()$BLAS, " threads=", blockqr:::.blas_threads(), "\n")
out <- NULL
for (n in c(5000, 20000, 1e5)) for (p in c(64, 100, 150, 200, 300, 500)) {
  if (n * p^2 > 6e9) next
  X <- matrix(rnorm(n*p), n); y <- rnorm(n)
  k <- if (n * p^2 > 1e9) 3 else 7
  tb <- median(replicate(k, system.time(.lm.fit(X, y))[[3]]))
  tf <- median(replicate(k, system.time(bqr_lm_fit(X, y, path = "blocked"))[[3]]))
  tq <- median(replicate(k, system.time(qr(X))[[3]]))
  tq2 <- median(replicate(k, system.time(bqr(X, path = "blocked"))[[3]]))
  r <- data.frame(n, p, base = tb, blocked = tf, sp_lm = round(tb/tf, 2), sp_qr = round(tq/tq2, 2), auto = bqr_use_blocked(n, p))
  print(r); out <- rbind(out, r)
}
write.csv(out, Sys.getenv("OUT"), row.names = FALSE)
