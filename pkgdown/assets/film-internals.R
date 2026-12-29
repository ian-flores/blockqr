# Kendall correlation for two rankings without ties.
library(blockqr)

x <- 1:8
y <- c(2, 4, 1, 3, 7, 5, 8, 6)

# Put the entries in the first judge’s order. Read the second judge’s ranks
# below.
y
#> [1] 2 4 1 3 7 5 8 6

# There are 28 pairs to compare. Each crossing is one reversed pair.
choose(length(y), 2)
#> [1] 28

# A direct count for this tiny example.
reversed <- outer(y, y, ">") & upper.tri(matrix(0, 8, 8))

# Six of the 28 pairs are reversed. The other 22 agree.
sum(reversed)
#> [1] 6

# During a merge, each rank that moves left passes larger ranks. Count those
# passes.
sort(y)
#> [1] 1 2 3 4 5 6 7 8

# With no ties, subtract the six disagreements from 22 agreements and divide
# by 28.
(22 - 6) / 28
#> [1] 0.5714286

# bcor() gives the same value. The sort avoids checking every pair.
bcor(x, y, method = "kendall")
#> [1] 0.5714286
