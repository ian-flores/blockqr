# Predict fuel economy from car weight in mtcars.
library(blockqr)

# Each point is one car. Weight is measured in thousands of pounds.
nrow(mtcars)
#> [1] 32

# Use the same formula and data arguments you would pass to lm().
fit <- blm(mpg ~ wt, data = mtcars)

# The fit has class lm. You can use the usual R methods.
class(fit)
#> [1] "lm"

# For a 3,000 pound car, set wt to 3.
car <- data.frame(wt = 3)

# predict() gives 21.3 miles per gallon. This small fit uses base R
# internally.
round(predict(fit, car)[[1]], 1)
#> [1] 21.3
