# Validation

*The figures below are a snapshot of the CSV files in `inst/validation/`. The website shows a summary on its [Compatibility](https://ian-flores.github.io/blockqr/articles/compatibility.html) page.*

`blockqr` promises base R’s results, only faster. The test suite
compares each function with base R on inputs chosen to break the fast
formulas (see [Compatibility](https://ian-flores.github.io/blockqr/articles/compatibility.html)), but hand-picked
inputs only find the problems someone thought of. This page describes
the checks that go further, what they found, and what is still
different. The scripts are in the package’s
[`validation/`](https://github.com/ian-flores/blockqr/tree/main/validation)
folder.

## Summary

| check | what it does | result |
|----|----|----|
| Random inputs | thousands of random inputs per function, compared with base R | 153,089 checks, 0 failures |
| R’s own tests | R’s regression tests and help examples, run with `blockqr` in place of base R | 79 of 90 files identical; the rest differ only by rounding |
| Other packages | tests and examples of 13 packages, run with `blockqr` in place of base R | 162 of 171 scripts identical; the rest differ only by rounding |
| Threads | every threaded kernel at 1, 2, 3 and 8 threads | bit-identical |
| BLAS libraries | the test suite with reference BLAS, OpenBLAS and Intel MKL | all pass |
| Memory checkers | AddressSanitizer and UndefinedBehaviorSanitizer (gcc and clang), valgrind, rchk | no reports |
| Accuracy | error against a 256-bit reference on hard inputs | as accurate as base R or more, except some ill-conditioned regressions (below) |
| Coverage | lines of R and C code run by the tests | 94% overall, 97% of the C code |

## Random inputs

`tests/testthat/test-fuzz.R` draws random inputs and compares every
result with base R: values (to `1e-10` relative to the largest value, or
exactly where `blockqr` promises bit-identical results), the pattern of
`NA`, `NaN` and infinities, all attributes, warnings and errors. The
inputs mix the cases that break fast formulas: missing values,
infinities, ties, constant and duplicated columns, columns that are
multiples of each other, offsets of `1e8`, values spanning nine orders
of magnitude, and zero, one or two rows. For `qr()`, `lm()` and `glm()`
the designs have exactly and nearly dependent columns, and the pivoting
decisions must be identical.

On CRAN the file runs 25 cases per function. A nightly GitHub Actions
job runs 5,000 per function with new seeds every night, and every
failure prints its seed. The last large run:

| test | random cases | checks | failures |
|:---|:---|:---|---:|
| bcor(), bcov() and bvar() agree with base R on random data | 10,000 | 23,271 | 0 |
| bdist() agrees with base R on random data | 10,000 | 10,000 | 0 |
| bscale() agrees with base R bit for bit on random data | 10,000 | 10,000 | 0 |
| bacf() agrees with base R on random series | 10,000 | 20,000 | 0 |
| bfilter() agrees with base R bit for bit on random series | 10,000 | 10,000 | 0 |
| bqr() makes the same pivoting decisions as qr() on random designs | 10,000 | 29,818 | 0 |
| blm() matches lm() on random rank-deficient designs | 10,000 | 50,000 | 0 |

This found three differences, all fixed. Two were in when `bcor()` warns
“the standard deviation is zero”: base R checks pairs of columns in a
particular loop, which skips a constant column with nothing before it,
but not one preceded by a column of `NA`s; `bcor()` now follows the same
loop. The third: Kendall correlations with a single complete row kept
their dimnames, where base R drops them.

## R’s own tests

R’s source ships regression tests (`tests/reg-tests-*.R` and others,
collected from decades of bug reports) and every help page has examples.
`validation/r-regtests.R` runs each file that calls a function `blockqr`
replaces twice: as is, and with `blockqr` swapped in for base R’s
functions inside the base and stats namespaces (`validation/shim.R`), so
that `lm()`, `glm()`, `nls()`, `anova()` and the rest use `blockqr`
internally. The two outputs are then compared line by line.

| kind             | files | identical |
|:-----------------|------:|----------:|
| regression tests |    23 |        16 |
| help examples    |    67 |        63 |

What differs:

- **Rounding.** Fits are identical to about 15 digits, not always to the
  last bit, so output printed with all digits, or a value right at a
  rounding boundary, can differ (an `nls()` iteration trace in the 7th
  digit; a coefficient that is exactly zero in theory printed as
  `-1.7e-15` instead of `-3.6e-16`).
- **One `identical()` test.** `reg-tests-1e.R` checks
  `identical(predict(lm(y ~ offset(x))), ...)` with exact equality; the
  intercept from `blockqr` is `-0.50000000000000011` instead of `-0.5`.

This found that errors and warnings from `bcor()`, `bcov()`, `bdist()`
and `bfilter()` could name an internal call instead of the user’s;
fixed.

## Other packages

`validation/revdep.R` does the same with the installed tests and the
help examples of packages that use these functions heavily (MASS,
cluster, sandwich, lmtest, vegan, zoo, forecast, psych, coop, tseries,
nlme, survival and mgcv).

| package  | scripts | identical |
|:---------|--------:|----------:|
| cluster  |       5 |         5 |
| coop     |       9 |         9 |
| forecast |       3 |         3 |
| lmtest   |      19 |        19 |
| MASS     |      28 |        25 |
| mgcv     |      13 |        13 |
| nlme     |       1 |         1 |
| psych    |      35 |        31 |
| sandwich |      23 |        23 |
| survival |       8 |         8 |
| tseries  |       3 |         3 |
| vegan    |      16 |        14 |
| zoo      |       8 |         8 |

This found real differences, all fixed:

- forecast’s tests fit several responses with one `lm()` call and check
  that the coefficients are *identical* to fitting each response alone.
  Base R guarantees that (each response goes through `dqrsl()` on its
  own); `blockqr` applied the reflectors to all responses in one BLAS
  call, which rounds differently. Each response is now processed alone.
- vegan stores parameters as attributes of a matrix and scales it;
  `scale()` keeps those attributes and `bscale()` dropped them.

A third difference showed up through ties. vegan’s `rankindex()` ranks
distances, and `bdist()` summed the coordinates in a different order
from base R, which turned some exactly tied distances into near-ties and
changed the ranks. The direct distance kernels now sum in base R’s order
and give its exact bits (see [Compatibility](https://ian-flores.github.io/blockqr/articles/compatibility.html)).

What still differs is rounding, and its consequences downstream:

- Coefficients that are zero in theory print as different tiny numbers
  (MASS examples).
- Iterative procedures stop at slightly different points: a restricted
  maximum likelihood score in vegan’s `pcnm` example differs in the 4th
  digit.
- psych’s `iclust()` merges clusters in a different order. That is not
  specific to `blockqr`: changing base R’s own correlation matrix by one
  unit in the last place reorders the clusters in the same example, so
  base R gives different clusters on a different BLAS too.

## Threads

`bdist()`, `bfilter()` and the Kendall and Spearman kernels of `bcor()`
split work over OpenMP threads. Each output is computed by one thread,
in a fixed order, so the number of threads cannot change the result:
`tests/testthat/test-threads.R` checks 1, 2, 3 and 8 threads give
bit-identical results (on a build with OpenMP; macOS builds without it
by default). This also found that `bcor()` ignored the `blockqr.threads`
option; fixed.

## BLAS libraries and memory checkers

On x86-64 Linux (Ubuntu 24.04, R 4.6.2; the sanitizers use R-devel):

| check | tool | result |
|:---|:---|:---|
| Test suite (1000 random cases per function) | reference BLAS and LAPACK | 34,095 checks, 0 failures |
| Test suite (1000 random cases per function) | OpenBLAS | 34,095 checks, 0 failures |
| Test suite (1000 random cases per function) | Intel MKL | 34,095 checks, 0 failures |
| Memory and undefined behaviour | gcc ASan + UBSan (rocker/r-devel-san) | 21,847 checks pass, no reports |
| Memory and undefined behaviour | clang ASan + UBSan (wch1/r-debug) | 21,847 checks pass, no reports |
| Memory | valgrind | 0 errors |
| PROTECT errors | rchk | none |

The Pearson correlation, the euclidean distances with the Gram shortcut,
and the blocked QR get their sums from BLAS, so their last bits depend
on the BLAS library. The test suite, with 1,000 random inputs per
function, passes under the reference BLAS, OpenBLAS and Intel MKL.

The sanitizers and valgrind run the test suite with the C code
instrumented to catch reads and writes outside allocated memory, use of
uninitialized values and undefined behaviour (such as integer overflow).
rchk checks that every R object the C code allocates is protected from
the garbage collector. These are the checks CRAN runs after a package is
accepted.

## Accuracy

Agreeing with base R does not mean either is accurate.
`validation/accuracy.R` computes the exact answer with 256-bit floating
point (Rmpfr) on inputs that lose digits, and reports each
implementation’s error: the largest difference from the exact result
relative to the largest exact value, so `1e-16` is full double
precision.

| function | input                                    | base R  | blockqr |
|:---------|:-----------------------------------------|:--------|:--------|
| cor      | 2000 x 4, offset 0                       | 1.4e-15 | 3.3e-16 |
| cor      | pairwise, 10% NA, offset 0               | 3.6e-15 | 2.2e-16 |
| cor      | 2000 x 4, offset 10000                   | 2.8e-15 | 2.1e-17 |
| cor      | pairwise, 10% NA, offset 10000           | 1.9e-15 | 3.3e-16 |
| cor      | 2000 x 4, offset 1e+08                   | 2.3e-15 | 4.4e-16 |
| cor      | pairwise, 10% NA, offset 1e+08           | 1.3e-14 | 7.8e-16 |
| dist     | 120 close rows, offset 0 (Gram path)     | 2.7e-16 | 2.7e-16 |
| dist     | 120 close rows, offset 1000 (Gram path)  | 4.0e-16 | 1.3e-16 |
| dist     | 120 close rows, offset 1e+06 (Gram path) | 0       | 0       |
| acf      | n 20000, 300 lags, offset 0 (FFT)        | 6.8e-15 | 3.3e-16 |
| acf      | n 20000, 300 lags, offset 1e+06 (FFT)    | 7.7e-14 | 7.7e-14 |
| filter   | n 5000, 101 terms, values 1 to 1e8       | 3.5e-16 | 3.5e-16 |
| scale    | 3000 x 6, offset 1e9                     | 4.3e-13 | 4.3e-13 |
| lm       | Longley (condition number ~ 5e9)         | 1.6e-15 | 6.7e-14 |
| lm       | Longley, panel = “level1”                | 1.6e-15 | 4.2e-15 |
| lm       | degree-9 polynomial on \[0, 1\]          | 5.5e-11 | 3.0e-10 |
| lm       | degree-9 polynomial, panel = “level1”    | 5.5e-11 | 7.2e-10 |

- `bcor()` is more accurate than base R: it sums with compensated
  (Neumaier) summation, where base R uses `long double`.
- `bacf()` uses the FFT, which is usually *more* accurate than the
  direct sums; with a large mean both are limited by the same rounding
  of the centred series.
- `bfilter()` and `bscale()` give base R’s exact bits.
- Regression coefficients on ill-conditioned designs can be less
  accurate than base R’s. On 40 random designs with condition numbers up
  to `1e12` the median error was 1.2 times base R’s (range 0.2 to 4),
  but on the Longley data it is 40 times larger and on a degree-9
  polynomial 5 times. Both are still far inside what the condition
  number allows (`5e9` and `1e12` times machine precision), and LAPACK’s
  QR behaves the same way: any blocked QR accumulates its updates in a
  different order from `dqrdc2`. `bqr(panel = "level1")` follows
  `dqrdc2`’s order inside a block; it fixes Longley but is worse on the
  polynomial, so it is not the default.

## Coverage

| file          | lines | covered |
|:--------------|------:|:--------|
| R/bacf.R      |    75 | 97%     |
| R/bcov.R      |   102 | 91%     |
| R/bdist.R     |    62 | 94%     |
| R/bfilter.R   |    45 | 93%     |
| R/blm.R       |    53 | 87%     |
| R/bqr.R       |    79 | 89%     |
| R/bscale.R    |    34 | 97%     |
| R/fits.R      |   316 | 84%     |
| src/bcov.c    |   599 | 100%    |
| src/bdist.c   |   418 | 91%     |
| src/bfilter.c |    48 | 94%     |
| src/bqr.c     |   339 | 99%     |
| src/bscale.c  |    38 | 100%    |
| src/init.c    |     4 | 100%    |
| src/ksum.h    |     7 | 100%    |

The lines not run are mostly argument checks and the branches of
`glm.fit()` copied from base R (step halving, empty models); the tests
of those branches compare with base R in `test-fits-branches.R`.

## Running the checks

``` sh
Rscript validation/fuzz.R 5000                     # random inputs
Rscript validation/r-regtests.R <R source> out/    # R's own tests
Rscript validation/revdep.R out/                   # other packages
Rscript validation/accuracy.R accuracy.csv         # needs Rmpfr
Rscript validation/coverage.R out/                 # needs covr
sudo bash validation/linux-checks.sh <tarball> . out/  # BLAS, sanitizers, valgrind, rchk
```

## What the unit tests check

### QR decomposition and model fits

The whole suite runs about 16,500 expectations. For the QR code, it runs
about 5,000 against `base::qr()`, `.lm.fit()`,
`lm.fit()`, `lm()` and `glm()`.

* **`rank` and `pivot` are identical** (`expect_identical`). This is
  checked on:
  - random full-rank matrices, tall and square, with `p` below, equal to,
    above, and not a multiple of the block size, and block sizes from 1
    to 200
  - wide matrices (`n < p`), `p = 1`, `n = 1`, all-zero and empty
    matrices
  - exact collinearity at the start, in the middle, at block boundaries
    and at the end; many duplicated columns; zero columns
  - near-collinearity from `1e-3` to `1e-10`, with `tol` in
    `{1e-7, 1e-4, 1e-3, 0.5}`
  - columns scaled by `1e-8` and `1e8`, including collinearity across a
    `1e16` scale gap
  - `model.matrix()` dummy-variable traps
  - a randomized fuzz of 150 designs (300 decompositions) mixing column
    scales, exact linear combinations, and columns within a factor of 2
    of the tolerance
* **Numeric results agree to `1e-10`** (relative, `all.equal`): the leading
  `rank` columns of `qr` and `qraux`, and the base `qr.*` functions applied
  to a `bqr` object. For ill-conditioned full-rank designs the tolerance
  scales with the condition number (capped at `1e-6`), because there the
  two algorithms can only agree to `cond(X) * eps`.
* **`NA` patterns are identical**, including on `mtcars` with an explicitly
  aliased term and an aliased copy of a factor.
* `blm()` and `bqr_glm.fit()` match `lm()` and `glm()` for coefficients,
  residuals, `effects`, `summary()`, `anova()`, `predict()` (including
  `se.fit`), `confint()`, `vcov()`, weights and offsets. They also match
  across the binomial, Poisson, Gaussian and Gamma families, and
  `singular.ok = FALSE` errors the same way.
* Non-finite input is an error, as in base. Column names are permuted as
  in `qr.default()`.

### Correlation, distances, scaling and time series

Every test compares against the base R function itself, on the same
input:

* **`bcor()`, `bcov()`, `bvar()`** (about 9,800 expectations): all five
  `use =` options, with and without `y`, Pearson and Spearman; vectors,
  integer, logical and data-frame input; `NA`, `NaN` and `Inf`; constant
  and all-missing columns; pairs of columns with no observations in
  common; `n` of 0, 1 and 2; badly conditioned columns (offsets of `1e8`,
  values near `1e150` and `1e-150`, and a bimodal column whose pairwise
  subsets see only one mode); and 30 random shapes and missing-value
  patterns. Warnings and error messages must match.
* **`bdist()`** (about 1,150): all six methods with `p` of 0.5 and 3 for
  Minkowski; `NA`, `NaN`, `Inf` and all-missing rows; `n` of 0, 1 and 2;
  labels, `diag` and `upper`; near-duplicate rows, tight distant
  clusters, exact duplicates and extreme scales for the euclidean
  shortcut; binary data across 64-bit word boundaries; and 1 vs 2
  threads, which must give identical results.
* **`bscale()`**: every combination of `center` and `scale` (logical and
  numeric), with `NA`, `NaN`, `Inf`, constant, empty and integer columns;
  compared with `identical()`.
* **`bacf()`**: all three types, `lag.max` from 0 to beyond the series
  length, `demean = FALSE`, large offsets, multivariate series, `ts`
  frequencies, missing values with `na.pass` (including lags with no
  pairs), zero variance and the error cases.
* **`bfilter()`**: filter lengths from 1 to the series length, one- and
  two-sided, circular or not, `NA`, `NaN` and `Inf`, multivariate series,
  the recursive method, and a series with a `1e12` spike.
