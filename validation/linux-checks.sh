#!/bin/bash
# Checks that need x86-64 Linux, run on a fresh Ubuntu 24.04 machine (we
# used a 16-core GCP c4-standard-16) with R from CRAN's Ubuntu repository:
#
#   1. benchmarks: other fast packages (bench_alternatives.R) and
#      run-to-run variation (bench_variance.R), on the idle machine first
#   2. the test suite, with 1,000 random cases per function, under three
#      BLAS/LAPACK libraries: reference, OpenBLAS and Intel MKL
#   3. the C code under gcc's and clang's AddressSanitizer and
#      UndefinedBehaviorSanitizer (rocker/r-devel-san, wch1/r-debug),
#      under valgrind, and through rchk (kalibera/rchk)
#
#   sudo bash linux-checks.sh <blockqr tarball> <dir with validation/ and inst/bench/> <results dir>
#
# Each step writes <results>/<step>.log; <results>/summary.txt has one line
# per step.

set -u
TARBALL=$(realpath "$1"); SRC=$(realpath "$2"); OUT=$(realpath -m "$3")
mkdir -p "$OUT"; cd "$OUT"
export DEBIAN_FRONTEND=noninteractive
NCPU=$(nproc)
summary() { echo "$*" | tee -a "$OUT/summary.txt"; }

### setup ###################################################################
{
  echo "libmkl-rt libmkl-rt/use-as-default-blas-lapack boolean false" | debconf-set-selections
  add-apt-repository -y multiverse
  apt-get update -qq
  apt-get install -y --no-install-recommends docker.io valgrind cmake libuv1-dev \
      libcurl4-openssl-dev libssl-dev libxml2-dev libblas3 liblapack3 \
      libopenblas0-pthread intel-mkl libgmp-dev libmpfr-dev
  Rscript -e 'install.packages(c("testthat", "Rfast", "coop", "parallelDist", "RcppEigen",
                                 "speedglm", "fastglm"), repos = "https://cloud.r-project.org",
                                 Ncpus = '"$NCPU"')'
  R CMD INSTALL "$TARBALL"
} > setup.log 2>&1
summary "setup: R $(Rscript -e 'cat(format(getRversion()))'), $(nproc) cores"

### 1. benchmarks (machine otherwise idle) ##################################
if [ -z "${SKIP_BENCH:-}" ]; then
Rscript "$SRC/inst/bench/bench_alternatives.R" "$OUT/alternatives.csv" > alternatives.log 2>&1
summary "alternatives: exit $?"
Rscript "$SRC/inst/bench/bench_variance.R" "$OUT/variance.csv" 15 > variance.log 2>&1
summary "variance: exit $?"
fi

### 2. test suite under three BLAS libraries ################################
TESTDIR=$(mktemp -d); tar -xzf "$TARBALL" -C "$TESTDIR"
cat > runtests.R <<'EOF'
library(testthat); library(blockqr)
cat("BLAS:", extSoftVersion()[["BLAS"]], "\nLAPACK:", La_library(), "\n")
cat("openmp:", .Call(blockqr:::C_has_openmp), " threads:", blockqr:::.default_threads(), "\n")
r <- as.data.frame(test_dir(commandArgs(TRUE)[1], reporter = "summary", package = "blockqr",
                            load_package = "installed", stop_on_failure = FALSE))
cat("expectations:", sum(r$nb), " failed:", sum(r$failed), " errors:", sum(r$error), "\n")
EOF
arch=x86_64-linux-gnu
for blas in reference openblas mkl; do
  case $blas in
    reference) b=/usr/lib/$arch/blas/libblas.so.3; l=/usr/lib/$arch/lapack/liblapack.so.3 ;;
    openblas)  b=/usr/lib/$arch/openblas-pthread/libblas.so.3; l=/usr/lib/$arch/openblas-pthread/liblapack.so.3 ;;
    mkl)       b=/usr/lib/$arch/libmkl_rt.so; l=/usr/lib/$arch/libmkl_rt.so ;;
  esac
  update-alternatives --set libblas.so.3-$arch "$b" >/dev/null
  update-alternatives --set liblapack.so.3-$arch "$l" >/dev/null
  # Ubuntu's threaded MKL wants Intel's OpenMP runtime; use gcc's instead
  MKL_THREADING_LAYER=GNU BLOCKQR_FUZZ_N=1000 Rscript runtests.R "$TESTDIR/blockqr/tests/testthat" > "tests-$blas.log" 2>&1
  summary "tests-$blas: $(grep -h '^expectations' tests-$blas.log)"
done
update-alternatives --set libblas.so.3-$arch /usr/lib/$arch/openblas-pthread/libblas.so.3 >/dev/null
update-alternatives --set liblapack.so.3-$arch /usr/lib/$arch/openblas-pthread/liblapack.so.3 >/dev/null

### 3. memory checkers (in parallel) ########################################
# AddressSanitizer crashes at startup with the high address-space
# randomization of recent kernels
sysctl -w vm.mmap_rnd_bits=28 > /dev/null
PKGDIR=$(mktemp -d); cp "$TARBALL" "$PKGDIR/"; TB=$(basename "$TARBALL")
cat > "$PKGDIR/san.sh" <<'EOF'
# run inside a sanitizer image: $1 = R binary (RDsan, RDcsan)
set -x
export ASAN_OPTIONS=detect_leaks=0:halt_on_error=0
export UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=0
# testthat's dependency fs needs libuv headers
(apt-get update -qq && apt-get install -y -qq libuv1-dev) > /dev/null 2>&1
$1 -e 'install.packages("testthat", repos = "https://cloud.r-project.org")'
$1 CMD INSTALL /pkg/*.tar.gz
mkdir -p /tmp/t && tar -xzf /pkg/*.tar.gz -C /tmp/t
cd /tmp/t/blockqr/tests && BLOCKQR_FUZZ_N=200 $1 -f testthat.R
EOF
(
  docker run --rm -v "$PKGDIR":/pkg rocker/r-devel-san bash /pkg/san.sh RD > asan-gcc.log 2>&1
  summary "asan-gcc: exit $?, reports: $(grep -c 'runtime error\|ERROR: AddressSanitizer' asan-gcc.log)"
) &
(
  docker run --rm -v "$PKGDIR":/pkg wch1/r-debug bash /pkg/san.sh RDcsan > asan-clang.log 2>&1
  summary "asan-clang: exit $?, reports: $(grep -c 'runtime error\|ERROR: AddressSanitizer' asan-clang.log)"
) &
(
  mkdir -p "$PKGDIR/rchk" && cp "$TARBALL" "$PKGDIR/rchk/"
  docker run --rm -v "$PKGDIR/rchk":/rchk/packages kalibera/rchk:latest "/rchk/packages/$TB" > rchk.log 2>&1
  summary "rchk: exit $?, $(grep -ciE 'protect|fresh pointer' rchk.log) suspicious lines"
) &
(
  cd "$TESTDIR/blockqr/tests"
  BLOCKQR_FUZZ_N=5 R -d "valgrind --track-origins=yes --error-exitcode=0" --vanilla -f testthat.R \
      > "$OUT/valgrind.log" 2>&1
  summary "valgrind: $(grep -h 'ERROR SUMMARY' "$OUT/valgrind.log" | tail -1)"
) &
wait
summary "all done"
touch "$OUT/all-done"
