# A price effect in the 300-store regression from the article.
library(blockqr)

library(splines)
set.seed(42)
effect <- rnorm(300, sd = 2)
d <- data.frame(
  store = factor(sample(sprintf("s%03d", 1:300), 1e5, TRUE)),
  day = sample(365, 1e5, TRUE),
  weekday = factor(sample(c("Mon", "Tue", "Wed", "Thu", "Fri", "Sat", "Sun"), 1e5, TRUE)),
  price = runif(1e5, 1, 10)
)
d$sales <- with(d, 50 + effect[as.integer(store)] +
  5 * sin(2 * pi * day/365) - 1.5 * price + rnorm(1e5, sd = 3))
form <- sales ~ store + ns(day, df = 12) + weekday * price

# The simulation covers 300 stores. We set sales to fall by 1.5 units per
# price unit.
nlevels(d$store)
#> [1] 300

# The model matrix has 100,000 rows and 325 columns.
dim(model.matrix(form, d))
#> [1] 100000    325

# The fitted price effect can differ by weekday. Friday is the reference
# day.
fit <- blm(form, data = d)

# A one-unit increase in price predicts 1.49 fewer sales, close to the
# simulated 1.5.
round(coef(fit)[["price"]], 2)
#> [1] -1.49

base <- lm(form, data = d)

# All 325 estimates agree with lm() within the default tolerance.
all.equal(coef(fit), coef(base))
#> [1] TRUE
