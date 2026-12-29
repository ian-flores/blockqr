# Simulate the stock returns and missing histories in the article.
library(blockqr)

set.seed(11)
market <- rnorm(5000, sd = .010)
sectors <- matrix(rnorm(50000, sd = .008), 5000)
beta <- runif(1000, .6, 1.4)
r <- outer(market, beta) + sectors[, rep(1:10, 100)] +
     matrix(rnorm(5e6, sd = .015), 5000)
late <- sample(1000, 300)
for (j in late) r[seq_len(sample(500:4000, 1)), j] <- NA
r[sample(length(r), 10000)] <- NA

# There are 5,000 days and 1,000 simulated stocks. Some histories have gaps.
dim(r)
#> [1] 5000 1000

# That leaves just 129 days out of 5,000.
sum(complete.cases(r))
#> [1] 129

# For this pair we can keep more than 2,500 days.
sum(complete.cases(r[, 1:2]))
#> [1] 2549

# Pairwise correlation uses the days when both stocks have a return.
p <- bcor(r, use = "pairwise.complete.obs")

both <- na.omit(r[, 1:2])

# The entry agrees with cor() on the two overlapping histories.
all.equal(p[1, 2], cor(both)[1, 2])
#> [1] TRUE
