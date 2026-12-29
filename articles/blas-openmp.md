# OpenBLAS and OpenMP, for newcomers

Two things outside the package decide how fast `blockqr` is: the
**BLAS** library R is linked to, and whether the package was built with
**OpenMP**. Both depend on how your copy of R was installed. This page
shows how to check what you have and what each one buys you.

## BLAS

BLAS is the standard set of routines R calls for matrix arithmetic. R
ships with a plain, untuned version, the **reference BLAS**. An
**optimized BLAS** (OpenBLAS, Apple Accelerate, Intel MKL) does the same
arithmetic with code tuned for the processor, and can use several cores.

[`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md),
[`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md) and
[`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md)
get all their speed from an optimized BLAS. With the reference BLAS they
would be slower than base R, so `blockqr` leaves those fits to base R
and you get base R’s speed.
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) and
[`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md) are
fast with either, and faster with an optimized one.

Check which BLAS your R uses:

``` r

sessionInfo()$BLAS
#> [1] "/usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3"
```

A file name containing `openblas`, `vecLib`, `Accelerate` or `mkl` is an
optimized BLAS. `libRblas` on its own, or `Rblas.dll` on Windows, is the
reference one. `blockqr` makes the same check, and this is what it found
on the machine that built this page:

``` r

library(blockqr)
bqr_use_blocked(n = 100000, p = 500)
#> [1] TRUE
```

`TRUE` means a model of that size goes to the blocked code; `FALSE`
means it is left to base R.

### Getting an optimized BLAS

Switching is done outside R, and changes speed, not results (beyond the
last digits). Restart R afterwards.

- **macOS, R from CRAN.** R includes a BLAS that calls Apple’s
  Accelerate. In Terminal:

  ``` sh
  cd /Library/Frameworks/R.framework/Resources/lib
  ln -sf libRblas.vecLib.dylib libRblas.dylib
  ```

  R from Homebrew already uses OpenBLAS.

- **Ubuntu and Debian.**

  ``` sh
  sudo apt install libopenblas0-pthread
  ```

  R from the distribution’s packages then picks it up.

- **Windows.** R from CRAN uses the reference BLAS and has no supported
  way to change it. If BLAS speed matters, run R under Linux, for
  example in WSL.

## OpenMP

OpenMP lets a package’s C code run a loop on several cores.
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md),
[`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)
and the rank correlations in
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) use
it. Without it they still run, and are still faster than base R, but on
one core.

A package has OpenMP only if the compiler that built it supports it. gcc
on Linux does. Apple’s compiler on macOS does not by default, so a
`blockqr` built from source on a Mac usually runs these on one thread.
This build:

``` r

.Call(blockqr:::C_has_openmp)
#> [1] TRUE
```

## Setting the number of threads

`blockqr`’s own threads default to the number of physical cores. Change
that for one call or for the session:

``` r

x <- matrix(rnorm(2000 * 50), nrow = 2000)
d <- bdist(x, threads = 2)        # one call
options(blockqr.threads = 2)      # every later call
```

Results do not depend on the number of threads.

The BLAS has its own threads, set before R starts with an environment
variable such as `OPENBLAS_NUM_THREADS` (or `OMP_NUM_THREADS`,
`MKL_NUM_THREADS`, `VECLIB_MAXIMUM_THREADS`, depending on the library):

``` sh
OPENBLAS_NUM_THREADS=4 Rscript my-analysis.R
```

`blockqr` already avoids running its own threads and the BLAS’s on top
of each other, so the defaults are usually right.

## What each function uses

| function | optimized BLAS | OpenMP |
|----|----|----|
| [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md), [`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md), [`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md) | needed | not used |
| [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md), [`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md), [`bvar()`](https://ian-flores.github.io/blockqr/reference/bcor.md) (Pearson) | helps | not used |
| [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) (Kendall, Spearman) | not needed | helps |
| [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md) | helps for euclidean, many columns | helps |
| [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md) | not used | helps |
| [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md), [`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md) | not used | not used |

[How it
works](https://ian-flores.github.io/blockqr/articles/internals.md)
describes the algorithms.

## On this page
