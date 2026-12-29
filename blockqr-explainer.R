# A timed correlation matrix. This run used one OpenBLAS thread on an M1 Pro.
library(blockqr)

set.seed(42)
x <- matrix(rnorm(1e7), nrow = 10000)
# Give each group of 100 columns a shared signal.
signal <- matrix(rnorm(1e5), 10000)
x <- x + signal[, rep(1:10, each = 100)]

# This simulated data set has 10,000 rows and 1,000 columns.
dim(x)
#> [1] 10000  1000

# There are 499,500 pairs above the diagonal.
choose(ncol(x), 2)
#> [1] 499500

# Median elapsed time in seconds. Run both functions on the same input.
seconds <- function(f) {
  median(replicate(3, system.time(f(x))[["elapsed"]]))
}

# Time cor() three times and take the median in seconds.
seconds(cor)
#> [1] 6.77

# bcor() uses a matrix product to compute the cross-products.
seconds(bcor)
#> [1] 0.318

a <- cor(x)
b <- bcor(x)

# Check the largest difference across all one million entries.
max(abs(a - b))
#> [1] 7.882583e-15

# all.equal() returns TRUE. Timings depend on your hardware and BLAS.
all.equal(a, b)
#> [1] TRUE
