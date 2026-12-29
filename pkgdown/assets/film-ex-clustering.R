# Cluster 4,000 simulated customers using 100 shopping features.
library(blockqr)

set.seed(11)
means <- matrix(rnorm(600, sd = .6), 6)
customers <- function(n) {
  group <- sample(6, n, replace = TRUE)
  means[group, ] + matrix(rnorm(n * 100), n)
}
# Reproduce the three samples used for timing before drawing the example.
for (n in c(2000, 4000, 6000)) invisible(customers(n))
x <- customers(4000)

# Each row is a simulated customer with 100 shopping measurements.
dim(x)
#> [1] 4000  100

# bdist() computes Euclidean distances between rows.
d <- bdist(x)

# The dist object stores each pair once. It fits straight into hclust().
length(d)
#> [1] 7998000

# Ward’s method builds this tree. The drawing groups the lowest branches for
# clarity.
tree <- hclust(d, method = "ward.D2")

# Read the six group sizes from left to right. They add up to 4,000.
rle(cutree(tree, 6)[tree$order])$lengths
#> [1] 639 679 655 670 675 682
