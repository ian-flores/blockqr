# Check for numerical agreement when the last few digits differ.
library(blockqr)

set.seed(12)
x <- matrix(rnorm(20000), 1000)
a <- cor(x)
b <- bcor(x)

# identical() returns FALSE for cor(x) and bcor(x) in this run.
identical(a, b)
#> [1] FALSE

# Start with row one, column two of the base R result.
sprintf("%.17f", a[1, 2])
#> [1] "-0.00886301866256201"

# The last digits can change when the two functions add terms in a different
# order.
sprintf("%.17f", b[1, 2])
#> [1] "-0.00886301866256197"

# The largest absolute difference in this example is below 1e-15.
max(abs(a - b))
#> [1] 1.457168e-16

# The matrices agree within the default tolerance.
all.equal(a, b)
#> [1] TRUE
