#!/bin/bash
# Path-cutoff measurements behind bqr_use_blocked()'s tall_max/tall_p_min
# and bdist()'s Gram cutoff (inst/bench/gcp/{arm,x86}/tall-qr-*.csv,
# dist-paths-*.csv, blas-threads.txt). Run on a fresh Ubuntu 24.04 VM
# (GCP c4a-standard-16 / c4-standard-16) from the package source directory
# after this setup (as root):
#   add the CRAN Ubuntu apt repository, then
#   apt-get install r-base-dev libopenblas0-pthread
#   Rscript -e 'install.packages("RhpcBLASctl")'
# Usage: bash inst/bench/run_cutoffs.sh <outdir> [extra]
out=$(realpath -m "${1:-cutoffs-out}"); mkdir -p "$out"/lib
R CMD INSTALL -l "$out"/lib . > "$out"/install.log 2>&1 || exit 1
export R_LIBS="$out"/lib
{ Rscript -e 'cat(R.version.string, "\n")'; lscpu | grep -E "^CPU\(s\)|Vendor ID|Model name"; Rscript -e 'si <- sessionInfo(); cat("BLAS:", si$BLAS, "\n"); cat("openmp:", .Call(blockqr:::C_has_openmp), "\n")'; } > "$out"/machine.txt 2>&1
{
echo "default: $(Rscript -e 'cat(blockqr:::.blas_threads())')"
echo "OPENBLAS_NUM_THREADS=1: $(OPENBLAS_NUM_THREADS=1 Rscript -e 'cat(blockqr:::.blas_threads())')"
echo "RhpcBLASctl set 1: $(Rscript -e 'RhpcBLASctl::blas_set_num_threads(1); cat(blockqr:::.blas_threads())')"
echo "RhpcBLASctl set 4: $(Rscript -e 'RhpcBLASctl::blas_set_num_threads(4); cat(blockqr:::.blas_threads())')"
echo "tall_max default: $(Rscript -e 'cat(blockqr:::.tall_max_default())')"
echo "tall_max under OPENBLAS_NUM_THREADS=1: $(OPENBLAS_NUM_THREADS=1 Rscript -e 'cat(blockqr:::.tall_max_default())')"
} > "$out"/blas-threads.txt 2>&1
Rscript inst/bench/bench_dist_paths.R 16 "$out"/dist-paths-16.csv > "$out"/dist16.log 2>&1
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript inst/bench/bench_dist_paths.R 1 "$out"/dist-paths-1.csv small > "$out"/dist1.log 2>&1
Rscript inst/bench/bench_tall.R default "$out"/tall-qr-default.csv > "$out"/tall-default.log 2>&1
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript inst/bench/bench_tall.R 1 "$out"/tall-qr-1.csv small > "$out"/tall-1.log 2>&1
if [ "$2" = extra ]; then Rscript inst/bench/bench_tall.R default "$out/tall-qr-extra-default.csv" extra > "$out/tall-extra.log" 2>&1; fi
