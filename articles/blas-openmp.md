# OpenBLAS and OpenMP, for newcomers

`blockqr` is fast for two reasons that live outside the package: the
**BLAS** library that R is linked to, and **OpenMP**, a compiler feature
for running a loop on several cores. Both depend on how your copy of R
was installed and built, not on `blockqr`. This page explains what they
are, how to see what you have, and what each `blockqr` function gets
from them.

## What BLAS is

BLAS stands for *Basic Linear Algebra Subprograms*. It is a standard
list of routines for vectors and matrices, with fixed names such as
`ddot` (the dot product of two vectors) and `dgemm` (multiply two
matrices). The list dates from the 1970s and 1980s. Many libraries
implement the same list, so a program that calls `dgemm` can use any of
them.

R uses BLAS whenever it multiplies matrices (`%*%`,
[`crossprod()`](https://rdrr.io/r/base/crossprod.html)), and LAPACK, a
larger library built on top of BLAS, for
[`solve()`](https://rdrr.io/r/base/solve.html),
[`chol()`](https://rdrr.io/r/base/chol.html),
[`eigen()`](https://rdrr.io/r/base/eigen.html) and
[`svd()`](https://rdrr.io/r/base/svd.html). Which library R calls is
decided when R is installed or started, not by your code.

The routines come in three levels:

| level | works on | example | arithmetic per number read |
|----|----|----|----|
| 1 | vector and vector | `ddot`, `daxpy` (`y <- a * x + y`) | about 1 |
| 2 | matrix and vector | `dgemv` (matrix times vector) | about 2 |
| 3 | matrix and matrix | `dgemm` (matrix times matrix) | grows with the matrix size |

The last column is why level 3 is where the speed is. A modern processor
can do arithmetic much faster than it can fetch numbers from main
memory. It keeps recently used numbers in a small, fast memory next to
the cores, the **cache**. A level 1 or level 2 routine uses each number
it reads once or twice, so it spends most of its time waiting for
memory. When you multiply two `n` by `n` matrices, each number takes
part in `n` multiplications. A good level 3 routine loads a tile of each
matrix into cache and reuses it many times before moving on. On the same
hardware it can do many times more arithmetic per second than a level 1
routine.

### Reference BLAS and optimized BLAS

The **reference BLAS** is the original, plain Fortran version. It gives
correct answers but is not tuned for any processor. R ships with its own
copy and uses it unless told otherwise. That includes the R installers
from CRAN for Windows and macOS.

An **optimized BLAS** implements the same routines with code tuned for
specific processors: cache-sized tiles, wide vector instructions, and
several threads (see below). The common ones are:

- **OpenBLAS**: open source, runs on most processors. Linux
  distributions package it, and Homebrew’s R on macOS uses it.
- **Apple Accelerate** (also called vecLib): part of macOS. CRAN’s macOS
  build of R includes a copy of R’s BLAS file linked to it.
- **Intel MKL** (oneMKL): Intel’s library, fastest on Intel processors.

Results can differ in the last digits between libraries, because they
add numbers in different orders. `blockqr`’s test suite passes with the
reference BLAS, OpenBLAS and MKL (see
[Compatibility](https://ian-flores.github.io/blockqr/articles/compatibility.md)).

### Which BLAS do you have?

[`sessionInfo()`](https://rdrr.io/r/utils/sessionInfo.html) prints the
BLAS and LAPACK files in use, and
[`extSoftVersion()`](https://rdrr.io/r/base/extSoftVersion.html) and
[`La_library()`](https://rdrr.io/r/base/La_library.html) give the same
in a form you can store. On the machine that built this page:

``` r

si <- sessionInfo()
si$BLAS
```

    ## [1] "/usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3"

``` r

si$LAPACK
```

    ## [1] "/usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so"

``` r

extSoftVersion()[["BLAS"]]
```

    ## [1] "/usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3"

``` r

La_version()
```

    ## [1] "3.12.0"

If the path ends in `libRblas` with nothing else in the name, you have
the reference BLAS. A name with `openblas`, `vecLib`/`Accelerate` or
`mkl` means an optimized one.

### Switching

Switching BLAS changes speed, not your code. It is done outside R, and R
must be restarted afterwards. The commands below change your system, so
they are not run here.

**macOS, R from CRAN.** R’s `lib` folder holds a reference BLAS and one
that calls Apple’s Accelerate. R uses whichever file `libRblas.dylib`
points to. The R for macOS FAQ gives these commands:

``` r

# In Terminal, not in R:
# cd /Library/Frameworks/R.framework/Resources/lib
# ln -sf libRblas.vecLib.dylib libRblas.dylib   # use Accelerate
# ln -sf libRblas.0.dylib libRblas.dylib        # back to reference
```

R from Homebrew is linked to OpenBLAS already.

**Ubuntu and Debian.** R from the distribution’s packages uses whatever
BLAS the system’s “alternatives” setting points to. Install OpenBLAS and
pick it:

``` r

# In a shell, not in R:
# sudo apt install libopenblas0-pthread
# sudo update-alternatives --config libblas.so.3-$(uname -m)-linux-gnu
# sudo update-alternatives --config liblapack.so.3-$(uname -m)-linux-gnu
```

Each `--config` command lists the installed libraries and asks for a
number. `blockqr`’s own validation script switches between reference
BLAS, OpenBLAS and MKL this way.

**Windows.** R from CRAN uses the reference BLAS in the file
`Rblas.dll`. The only way to change it is to replace that file (and
`Rlapack.dll`) with an optimized build, which R does not provide or
support. That is harder and easier to get wrong than on macOS or Linux.
If BLAS speed matters, running R under Linux (for example in WSL) is the
simpler route.

## Threads and cores

A **core** is one processing unit of the CPU; a laptop has 8 to 16 of
them. A **thread** is one sequence of instructions that the operating
system runs on a core. A program with one thread uses one core, however
many there are. To use more cores, the program must split its work into
several threads that run at the same time.

OpenBLAS, Accelerate and MKL do this inside each call. A large `dgemm`
is split into pieces, and each piece runs on its own thread. By default
OpenBLAS starts one thread per core. This only pays when there is enough
work in one call. A call on a small matrix spends more time handing out
the pieces than doing them.

## What OpenMP is

**OpenMP** is a feature of C, C++ and Fortran compilers. It lets the
author of C code mark a loop with one line,

``` c
#pragma omp parallel for num_threads(nthreads)
for (int i = 0; i < n; i++) { /* work on item i */ }
```

and the compiler then produces code that splits the loop’s iterations
across `nthreads` threads. Without OpenMP support, the compiler ignores
that line and the loop runs on one thread. The answer is the same either
way; only the speed changes.

An R package gets OpenMP only if the compiler that built it supports it.
R records the right compiler flag for its toolchain, and a package opts
in by using it (`blockqr` does, in `src/Makevars`). On Linux, R’s usual
compiler (gcc) supports OpenMP. On macOS, Apple’s compiler (clang) does
not support it out of the box, so packages built there from source
usually run single-threaded. Whether CRAN’s ready-built macOS binaries
have it depends on how CRAN’s build machines are set up. `blockqr` has
an internal check:

``` r

.Call(blockqr:::C_has_openmp)   # internal; may change
```

    ## [1] TRUE

``` r

parallel::detectCores(logical = FALSE)
```

    ## [1] 4

## Too many threads: oversubscription

OpenMP threads and BLAS threads are separate groups. Neither knows about
the other. If a program runs 16 OpenMP threads and, between or inside
them, calls a BLAS that starts its own 16 threads, 32 busy threads now
compete for 16 cores. This is **oversubscription**. The operating system
keeps switching cores between threads, each switch throws away what was
in cache, and the program can get slower than it was on one thread.

`blockqr` ran into this. On a 16-core x86 Linux server, the Gram path of
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
(described below) mixes large OpenBLAS `dgemm` calls with an OpenMP
loop. With 16 threads of each, it was several times *slower* than the
same code on one thread. On a 16-core ARM server with the same setup,
threads helped.

``` r

op <- desert_par()
layout(matrix(c(1, 1, 2, 3), 2, byrow = TRUE), heights = c(0.12, 1),
       widths = c(1.35, 1))
par(mar = c(0, 0, 0, 0)); plot.new()
legend("center", horiz = TRUE, bty = "n", cex = 0.85, text.col = ink,
       legend = c("1 thread", "16 OpenMP + 16 OpenBLAS threads"),
       pch = 21, pt.bg = c(bg, ink), col = ink, pt.cex = 1.2)
lab <- sprintf("%s x %d", format(unique(ov[, c("n", "p")])$n, big.mark = ","),
               unique(ov[, c("n", "p")])$p)
lmar <- max(strwidth(lab, "inches", cex = 0.85)) / par("csi") + 1.2
xat <- c(0.01, 0.03, 0.1, 0.3, 1, 3)
for (m in c("arm", "x86")) {
    d <- ov[ov$machine == m, ]; nr <- nrow(d); y <- seq_len(nr)
    col <- if (m == "arm") blue else red
    par(mar = c(4.2, if (m == "arm") lmar else 1, 2.2, 1.2))
    plot(NA, xlim = c(0.004, 3), ylim = c(nr + 0.5, 0.5), log = "x",
         axes = FALSE, xlab = "seconds (log scale)", ylab = "", yaxs = "i")
    for (j in y) if (j %% 2 == 0)
        rect(1e-3, j - 0.5, 10, j + 0.5, col = "#f3ead8", border = NA)
    abline(v = xat, col = grid)
    axis(1, at = xat, labels = format(xat, drop0trailing = TRUE), lwd = 0,
         lwd.ticks = 0, gap.axis = 0)
    if (m == "arm") axis(2, at = y, labels = lab, lwd = 0, lwd.ticks = 0,
                         col.axis = ink)
    title(c(arm = "ARM (Axion), 16 cores", x86 = "x86 (Xeon), 16 cores")[[m]],
          adj = 0, col.main = ink, font.main = 2, cex.main = 1)
    segments(d$gram_sec.1, y, d$gram_sec.16, y, col = col, lwd = 2)
    points(d$gram_sec.1, y, pch = 21, bg = bg, col = col, cex = 1.2, lwd = 1.6)
    points(d$gram_sec.16, y, pch = 21, bg = col, col = bg, cex = 1.3)
}
```

![Dot plot of the time of bdist()'s Gram path for euclidean distances,
on one thread (hollow) and 16 threads (filled), on an ARM and an x86
16-core Linux server, log scale. On x86, 16 threads made every case
slower, for example 0.349 s to 1.617 s for 10,000 rows by 50 columns and
0.107 s to 0.181 s for 3,000 by 500. On ARM, 16 threads made the larger
cases faster, for example 0.199 s to 0.055 s for 3,000 by
500.](blas-openmp_files/figure-html/oversub-plot-1.png)

``` r

par(op)
```

Rows are matrix sizes (rows x columns). Where the filled point is to the
right of the hollow one, more threads made it slower. Because of this,
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
with several threads uses its own threaded “direct” kernel unless there
are many columns (300 or more on ARM Linux, 1,000 or more elsewhere),
and uses the BLAS path only where it is clearly ahead. A later grid of
5,000 to 20,000 rows by 4 to 500 columns confirmed both cutoffs: on ARM
the direct kernel was faster below 200-300 columns from 10,000 rows and
the BLAS path from 300 columns; on x86 the BLAS path was slower than the
direct kernel at every size, by 1.4 to 28 times. The option
`blockqr.dist_gram_min` sets the cutoff.

Base R’s [`qr()`](https://rdrr.io/r/base/qr.html) shows the same problem
in a milder form. It makes many small level 1 BLAS calls, and with
multithreaded OpenBLAS each call pays for starting the threads. On the
Mac below, base [`qr()`](https://rdrr.io/r/base/qr.html) took about
twice as long with OpenBLAS threads as without.

On the Linux servers it went the other way: there OpenBLAS’s threads
made base [`qr()`](https://rdrr.io/r/base/qr.html) and
[`lm()`](https://rdrr.io/r/stats/lm.html) faster, while `blockqr`’s
blocked code, whose blocks still contain many small level 2 BLAS calls,
gained less. For very tall matrices with fewer than 300 columns and more
than about 300 rows per column (100,000 x 200, say), base R’s code was
then as fast or faster. So on Linux, when the BLAS reports more than one
thread, `path = "auto"` leaves such matrices to base R (see
[`?bqr_use_blocked`](https://ian-flores.github.io/blockqr/reference/bqr_use_blocked.md)).
`blockqr` asks the BLAS for its thread count on each call (OpenBLAS,
FlexiBLAS, MKL and BLIS can be asked; with other BLAS libraries the
count is unknown and the condition is not applied), so a change made
with RhpcBLASctl takes effect at once.

``` r

op <- desert_par()
vals <- rbind(qs("qr_dqrdc2", "1"), qs("qr_dqrdc2", "default"),
              qs("bqr_nb32", "1"), qs("bqr_nb32", "default"))
cols <- c(gold, "#e3c98f", red, "#d49a8c")
par(mar = c(4.2, 4.6, 1, 10))
b <- barplot(vals, beside = TRUE, col = cols, border = NA, axes = FALSE,
             names.arg = paste(format(ps, big.mark = ","), "columns"),
             ylim = c(0, max(vals) * 1.12), ylab = "seconds (lower is faster)",
             col.axis = ink)
abline(h = pretty(c(0, max(vals))), col = grid)
barplot(vals, beside = TRUE, col = cols, border = NA, axes = FALSE, add = TRUE,
        names.arg = rep("", length(ps)))
axis(2, at = pretty(c(0, max(vals))), lwd = 0, lwd.ticks = 0)
text(b, vals, sprintf("%.1f", vals), pos = 3, cex = 0.7, col = muted, xpd = NA)
legend(par("usr")[2], par("usr")[4], xpd = NA, bty = "n", cex = 0.85,
       text.col = ink, fill = cols, border = NA,
       legend = c("qr(), 1 thread", "qr(), all cores", "bqr(), 1 thread",
                  "bqr(), all cores"))
```

![Grouped bar chart of time in seconds for a QR decomposition of 100,000
rows on an Apple Silicon Mac with OpenBLAS, at 200, 500 and 1,000
columns. Base R's qr() takes 1.10, 7.05, 29.60 s on one thread and 2.64,
15.05, 64.45 s with all cores; blockqr's bqr() takes 0.54, 2.04, 9.31 s
on one thread and 0.33, 1.10, 3.73 s with all
cores.](blas-openmp_files/figure-html/qr-threads-plot-1.png)

``` r

par(op)
```

### Setting thread counts

Thread counts are read from **environment variables**, which must be set
before R starts, because the BLAS reads them when it is loaded:

- `OPENBLAS_NUM_THREADS`: threads for OpenBLAS.
- `OMP_NUM_THREADS`: the default for OpenMP code. Some OpenBLAS builds
  (including Homebrew’s) use OpenMP for their own threads, and then this
  is the variable that counts; `blockqr`’s benchmarks set both.
- `MKL_NUM_THREADS` and `VECLIB_MAXIMUM_THREADS` do the same for MKL and
  Accelerate.

``` r

# In a shell, for one run:
#   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript my-analysis.R
# Or for every session, in ~/.Renviron:
#   OPENBLAS_NUM_THREADS=4
```

To change the BLAS thread count from inside a running R session, the
[RhpcBLASctl](https://CRAN.R-project.org/package=RhpcBLASctl) package
calls the library directly:

``` r

RhpcBLASctl::blas_get_num_procs()
RhpcBLASctl::blas_set_num_threads(1)
```

`blockqr`’s own OpenMP threads are set separately, by the `threads`
argument of
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md) and
[`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md),
or by the option `blockqr.threads` (also used by the Kendall and
Spearman code in
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md)). The
default is the number of physical cores. `blockqr` passes this number to
every OpenMP loop explicitly, so `OMP_NUM_THREADS` does not change it.
Neither the argument nor the option changes the BLAS’s threads.

``` r

options(blockqr.threads = 4)          # all blockqr OpenMP loops
d <- blockqr::bdist(x, threads = 2)   # one call
```

Results do not depend on the number of threads: `blockqr`’s tests check
every threaded kernel at 1, 2, 3 and 8 threads for identical output.

## How `blockqr` uses them

### Blocking: turning level 2 work into level 3 work

The main idea of `blockqr` is to rearrange a computation so that most of
it is matrix-matrix work (level 3), the kind an optimized BLAS is good
at. The QR decomposition behind
[`lm()`](https://rdrr.io/r/stats/lm.html) is the clearest case.

``` r

op <- desert_par()
par(mfrow = c(1, 2), mar = c(1.2, 0.5, 2.6, 0.5))
grid_panel <- function(title, hl, note) {
    nr <- 8; nc <- 12
    plot(NA, xlim = c(0, nc), ylim = c(-1.6, nr), asp = 1, axes = FALSE,
         xlab = "", ylab = "")
    rect(0, 0, nc, nr, col = "#f3ead8", border = NA)
    rect(max(hl), 0, nc, nr, col = "#ead9b8", border = NA)
    rect(min(hl) - 1, 0, max(hl), nr, col = red, border = NA)
    segments(0:nc, 0, 0:nc, nr, col = bg, lwd = 1.2)
    segments(0, 0:nr, nc, 0:nr, col = bg, lwd = 1.2)
    arrows(max(hl) + 0.2, nr / 2, nc - 0.4, nr / 2, col = ink, lwd = 2,
           length = 0.08)
    text(nc / 2, -0.8, note, cex = 0.8, col = ink)
    title(title, adj = 0, col.main = ink, font.main = 2, cex.main = 0.95)
}
grid_panel("Base R: one column at a time (level 1)", 1,
           "repeat for each of 12 columns: 12 passes")
grid_panel("blockqr: 4 columns at a time (level 3)", 1:4,
           "repeat for each block of 4: 3 passes")
```

![Diagram of two 8 by 12 grids standing for a matrix. Left, column at a
time: one highlighted column is applied to every column to its right,
and this repeats 12 times, so the whole remaining matrix is read once
per column. Right, blocked: a highlighted block of 4 columns is applied
to everything to its right in one matrix-matrix step, so the remaining
matrix is read once per block of 4
columns.](blas-openmp_files/figure-html/blocking-diagram-1.png)

``` r

par(op)
```

Base R’s QR (LINPACK’s `dqrdc2`) takes one column, computes a reflection
from it, and applies that reflection to every column to its right with
level 1 BLAS calls, one column at a time. Each step reads the whole
remaining matrix to do a little arithmetic on it. `blockqr` computes the
reflections for a block of 32 columns first, then applies all 32 to the
rest of the matrix at once with level 3 calls. The arithmetic is about
the same; the remaining matrix is read once per block instead of once
per column.

### Function by function

| function | through BLAS | through OpenMP | neither |
|----|----|----|----|
| [`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md), [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md), [`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md), [`bqr_lm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm.fit.md) | yes: `dgemm`, `dtrmm`, `dsyrk` (level 3) for the block update; `dgemv`, `dtrmv` (level 2) within a block | no |  |
| [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md), [`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md), [`bvar()`](https://ian-flores.github.io/blockqr/reference/bcor.md), Pearson | yes: `dsyrk` or `dgemm` for all cross products | no |  |
| [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) Spearman | yes, after ranking (Pearson on the ranks) | yes: ranking columns |  |
| [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) Kendall | no | yes: pairs of columns |  |
| [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md), euclidean, enough columns (“Gram” path) | yes: `dgemm` on tiles | yes: finishing each tile |  |
| [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md), all other cases | no | yes: tiles of pairs of rows; binary distances with bit counts |  |
| [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md) | no | yes: blocks of outputs |  |
| [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md) | no | no | uses R’s own fast Fourier transform ([`stats::mvfft()`](https://rdrr.io/r/stats/fft.html)) |
| [`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md) | no | no | one pass per column |

What this means in practice:

- **QR and model fits**
  ([`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md),
  [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md),
  [`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md)).
  All their speed comes through BLAS. With the reference BLAS the same
  calls run in plain, untuned code on one core, and the blocked QR is
  then *slower* than base R’s: 0.6-0.9x for the QR and 0.4-0.8x for
  least squares, at every size measured. So `path = "auto"` detects the
  reference BLAS (R’s `Rblas`, or a netlib `libblas`) and leaves these
  fits to base R; on Windows, where the BLAS cannot be identified, it
  assumes `Rblas.dll`. If you have replaced it with an optimized build,
  tell `blockqr` with `options(blockqr.fast_blas = TRUE)`. With OpenBLAS
  or Accelerate you get tuned code and, with threads, all cores. OpenMP
  does not matter here.
- **Pearson correlation and covariance**. The same: the cross products
  are one `dsyrk` or `dgemm` call (a few for pairwise-complete data), so
  an optimized, threaded BLAS gives most of the speed. The means and
  sums of squares are computed in `blockqr`’s own C code, with a careful
  summation that is as accurate as base R’s.
- **Kendall and Spearman correlation**. Kendall uses a faster algorithm
  (sorting instead of comparing every pair of observations), which helps
  with any BLAS. Its threads come from OpenMP.
- **Distances**. Every method except euclidean on many columns is
  `blockqr`’s own code, so BLAS does not matter; OpenMP decides whether
  it uses one core or all of them. Without OpenMP,
  [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
  still gains from reading memory in order and from cache-sized tiles.
- **[`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)**
  is `blockqr`’s own code, faster on one core, and threaded with OpenMP.
- **[`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md)
  and
  [`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md)**
  are faster on one core and use neither.

If you can only change one thing: an optimized BLAS speeds up the QR,
model and correlation functions; an OpenMP build speeds up
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md),
[`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)
and rank correlations on many cores. The
[benchmarks](https://ian-flores.github.io/blockqr/articles/benchmarks.md)
were run with OpenBLAS on all machines, and with OpenMP on the Linux
servers (and on the Mac, for the “all cores”
[`dist()`](https://rdrr.io/r/stats/dist.html) and
[`filter()`](https://rdrr.io/r/stats/filter.html) figures).

## Summary

- BLAS is a standard set of linear-algebra routines. R uses whichever
  library it is linked to. Check with
  [`sessionInfo()`](https://rdrr.io/r/utils/sessionInfo.html).
- Level 3 (matrix-matrix) routines are fast because they reuse data in
  cache. `blockqr` rearranges work so that as much as possible is level
  3.
- OpenMP lets C code spread a loop across cores. A package has it only
  if the compiler that built it supports it.
- BLAS threads and OpenMP threads are separate; too many of both at once
  can make code slower. Control BLAS threads with environment variables
  or RhpcBLASctl, and `blockqr`’s threads with `threads =` or
  `options(blockqr.threads = )`.
