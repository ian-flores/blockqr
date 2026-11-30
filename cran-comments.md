## Submission

This is a new submission.

`blockqr` provides a blocked (level-3 BLAS) Householder QR that reproduces
the limited pivoting, rank decisions and storage format of R's LINPACK
`dqrdc2`, plus drop-in replacements for `lm()` (`blm()`) and a fitting
method for `glm()`. The fitting functions are adapted from R's own `stats`
code, which is why the package is GPL (>= 2) and lists R Core as copyright
holder for those parts.

## Test environments

* local: macOS (Apple Silicon), R 4.5.2, OpenBLAS 0.3.31
* GitHub Actions: macOS (release), Windows (release), Ubuntu (devel,
  release, oldrel-1), Ubuntu release with OpenBLAS
* win-builder: R-devel and R-release

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new release.
