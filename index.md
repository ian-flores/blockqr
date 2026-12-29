# Faster statistics for *large matrices.*

Keep your R formulas and function arguments. Change `cor(x)` to
`bcor(x)` or [`lm()`](https://rdrr.io/r/stats/lm.html) to
[`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md). Small
inputs still use base R.

Install from R-universe

Copy

```
install.packages("blockqr", repos = c(
  "https://ian-flores.r-universe.dev",
  "https://cloud.r-project.org"
))
```

R 4.1 or later. Linux builds need a compiler.

[![Play the 32-second comparison of cor and bcor with
music](blockqr-explainer.jpg)](https://ian-flores.github.io/blockqr/blockqr-explainer.mp4)

cor(x)6.770 s

bcor(x)0.318 s

10,000 rows × 1,000 columns. Median of three runs on an Apple M1 Pro
with one OpenBLAS thread.
[`all.equal()`](https://rdrr.io/r/base/all.equal.html) returned `TRUE`.

[Download the timed
example](https://ian-flores.github.io/blockqr/blockqr-explainer.R) [How
close are the
results?](https://ian-flores.github.io/blockqr/articles/compatibility.md)

## Try it in R

Pick a calculation to compare the two calls on your machine. The
examples time each call once, then check that the results agree.

Correlation `cor → bcor`

Linear regression `lm → blm`

Clustering `dist → bdist`

5,000 rows × 200 columns

Copy

```
library(blockqr)
set.seed(42)
x <- matrix(rnorm(5000 * 200), 5000)

system.time(a <- cor(x))
system.time(b <- bcor(x))
all.equal(a, b)
```

The last few digits can differ. Here,
[`all.equal()`](https://rdrr.io/r/base/all.equal.html) checks whether
the matrices agree within R’s default tolerance.

[Try data with missing values
→](https://ian-flores.github.io/blockqr/articles/ex-correlation.md)

10,000 rows × 200 predictors

Copy

```
library(blockqr)
set.seed(42)
x <- matrix(rnorm(10000 * 200), 10000)
y <- rnorm(nrow(x))

system.time(a <- lm(y ~ x))
system.time(b <- blm(y ~ x))
all.equal(coef(a), coef(b))
```

Large fits benefit from an optimized BLAS. The fitted object still works
with [`summary()`](https://rdrr.io/r/base/summary.html) and
[`predict()`](https://rdrr.io/r/stats/predict.html).

[Fit a 300-store model
→](https://ian-flores.github.io/blockqr/articles/large-model.md)

1,500 rows × 80 features

Copy

```
library(blockqr)
set.seed(42)
x <- matrix(rnorm(1500 * 80), 1500)

system.time(a <- dist(x))
system.time(b <- bdist(x))
all.equal(as.vector(a), as.vector(b))
tree <- hclust(b)
```

Pass the result of
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
directly to [`hclust()`](https://rdrr.io/r/stats/hclust.html). Both
distance objects store one value per pair of rows.

[Cluster 4,000 customers
→](https://ian-flores.github.io/blockqr/articles/ex-clustering.md)
