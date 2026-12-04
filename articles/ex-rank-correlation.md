# Example: rank correlation on long data

A survey team wants Kendall’s tau between eight questionnaire items
answered on a 1-to-5 scale by a large national sample. Rank correlation
suits ordered answers with many ties, but `cor(method = "kendall")`
compares every pair of respondents, so its time grows with the square of
the sample size. This example compares it with
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md),
which gives identical results.

The timings below were produced when this site was built, on a GitHub
Actions runner (a small virtual machine), so treat them as illustrative.
On your own machine the gap is usually larger.

``` r

library(blockqr)
library(tibble)
```

## The data

Simulated answers of 200,000 respondents to eight items. Each answer is
a respondent’s general attitude plus item-specific noise, cut into five
ordered categories, so there are many ties.

``` r

set.seed(3)
n <- 200000
attitude <- rnorm(n)
answer <- function(loading) {
    latent <- loading * attitude + rnorm(n)
    as.integer(cut(latent, c(-Inf, -1.2, -0.4, 0.4, 1.2, Inf)))
}
survey <- tibble(q1 = answer(0.5), q2 = answer(0.6), q3 = answer(0.7),
                 q4 = answer(0.8), q5 = answer(0.9), q6 = answer(1.0),
                 q7 = answer(1.1), q8 = answer(1.2))
survey
#> # A tibble: 200,000 × 8
#>       q1    q2    q3    q4    q5    q6    q7    q8
#>    <int> <int> <int> <int> <int> <int> <int> <int>
#>  1     3     2     2     4     3     3     1     2
#>  2     5     3     2     1     2     2     1     3
#>  3     2     4     1     5     4     1     3     5
#>  4     3     3     3     2     2     3     2     2
#>  5     3     4     4     4     1     4     2     3
#>  6     2     3     4     2     1     3     4     1
#>  7     1     1     3     1     2     5     3     3
#>  8     4     2     5     5     5     4     4     5
#>  9     2     2     1     4     2     1     3     4
#> 10     3     4     4     4     5     4     5     5
#> # ℹ 199,990 more rows
table(survey$q1)
#> 
#>     1     2     3     4     5 
#> 28340 44010 55578 43771 28301
items <- as.matrix(survey)  # cor() and bcor() work on the numeric matrix
```

## Kendall’s tau

Base R’s Kendall is far too slow to run on all 200,000 respondents while
this page builds, so the live comparison uses the first 2,000, 4,000 and
8,000. Base R is timed once;
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) is
the median of three runs.

``` r

sizes <- c(2000, 4000, 8000)
kendall <- do.call(rbind, lapply(sizes, function(m) {
    x <- items[1:m, ]
    base <- ex_time(cor(x, method = "kendall"), times = 1)
    fast <- ex_time(bcor(x, method = "kendall"))
    stopifnot(identical(attr(base, "value"), attr(fast, "value")))
    tibble(respondents = m, base = c(base), fast = c(fast),
           speedup = round(base / fast))
}))
kendall
#> # A tibble: 3 × 4
#>   respondents  base    fast speedup
#>         <dbl> <dbl>   <dbl>   <dbl>
#> 1        2000  1.66 0.00200     828
#> 2        4000  7.29 0.00400    1823
#> 3        8000 31.0  0.00900    3447
```

The results are not just close:
[`identical()`](https://rdrr.io/r/base/identical.html) holds at every
size, because
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md)
counts concordant and discordant pairs exactly (as integers) and then
does the same final arithmetic as base R, including the tie correction.

``` r

ex_speedup_chart(
    tibble(x = kendall$respondents, speedup = kendall$base / kendall$fast,
           group = "Kendall, 8 items"),
    xlab = "respondents (rows)",
    title = "Kendall's tau, bcor() vs cor(), live run when this page was built")
```

![Line chart of the speedup of bcor(method = 'kendall') over cor(method
= 'kendall') against the number of respondents (2,000, 4,000 and 8,000)
for eight items. The speedup rises steeply with the number of
respondents, far above the dashed 1x
line.](ex-rank-correlation_files/figure-html/kendall-growth-1.png)

The speedup keeps growing with the number of rows. Base R compares every
pair of respondents, about `n^2 / 2` comparisons per pair of items;
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) sorts
the data and counts inversions, about `n log n` steps. Doubling the
sample roughly quadruples the base R time but only doubles the
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) time.

### The full sample

[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md)
handles all 200,000 respondents directly:

``` r

t_full <- ex_time(tau <- bcor(items, method = "kendall"), times = 1)
ex_fmt_s(c(t_full))
#> [1] "0.33 s"
round(tau[1:4, 1:4], 3)
#>       q1    q2    q3    q4
#> q1 1.000 0.167 0.188 0.207
#> q2 0.167 1.000 0.218 0.236
#> q3 0.188 0.218 1.000 0.265
#> q4 0.207 0.236 0.265 1.000
```

Base R was not run at this size. Its time grows with the square of the
number of rows, so the 8,000-row run above gives an estimate (an
extrapolation, not a measurement):

``` r

base_est <- kendall$base[3] * (n / 8000)^2
c(estimated_minutes = round(base_est / 60))
#> estimated_minutes 
#>               323
```

So a job estimated to take base R about 323 minutes takes
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) 0.33
s.

## Spearman’s rho

Spearman’s rho ranks each column and then computes a Pearson correlation
of the ranks. With complete data the ranking dominates the time, and
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) ranks
exactly as base R does, so the gain on long, narrow data is modest:

``` r

base_sp <- ex_time(cor(items, method = "spearman"))
fast_sp <- ex_time(bcor(items, method = "spearman"))
all.equal(attr(base_sp, "value"), attr(fast_sp, "value"))
#> [1] TRUE
c(base = c(base_sp), blockqr = c(fast_sp),
  speedup = round(c(base_sp) / c(fast_sp), 1))
#>    base blockqr speedup 
#>   0.283   0.055   5.100
```

Skipped questions are where Spearman gets slow. With
`use = "pairwise.complete.obs"`, base R loops over every pair of items
in R and re-ranks the respondents both items have in common. Here is a
longer questionnaire, 40 items answered by 20,000 respondents, each
skipping about 5% of the items:

``` r

m <- 20000
att <- rnorm(m)
long_form <- sapply(1:40, function(j)
    as.integer(cut(0.6 * att + rnorm(m), c(-Inf, -1.2, -0.4, 0.4, 1.2, Inf))))
long_form[sample(length(long_form), length(long_form) %/% 20)] <- NA
base_pw <- ex_time(cor(long_form, method = "spearman",
                       use = "pairwise.complete.obs"), times = 1)
fast_pw <- ex_time(bcor(long_form, method = "spearman",
                        use = "pairwise.complete.obs"))
all.equal(attr(base_pw, "value"), attr(fast_pw, "value"))
#> [1] TRUE
c(base = c(base_pw), blockqr = c(fast_pw),
  speedup = round(c(base_pw) / c(fast_pw), 1))
#>    base blockqr speedup 
#>   3.806   0.102  37.300
```

[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) sorts
each column once and reads off each pair’s ranks in a single pass in C.

``` r

ex_time_chart(tribble(
    ~case,                    ~base,       ~fast,
    "complete, 200,000 x 8",  c(base_sp),  c(fast_sp),
    "pairwise, 20,000 x 40",  c(base_pw),  c(fast_pw)),
    title = "Spearman's rho, live run",
    fast_label = "bcor()", base_label = "cor()")
```

![Paired horizontal bar chart of seconds for Spearman's rho: complete
data with 200,000 rows and 8 items, where the gain is modest, and
pairwise-complete data with 20,000 rows, 40 items and skipped answers,
where bcor() is much faster. Each pair is labelled with its
speedup.](ex-rank-correlation_files/figure-html/spearman-1.png)

## When it does not help

Spearman’s rho on complete data gains little, because both versions
spend most of their time ranking; the gain there comes only from the
correlation step, which matters once there are many columns. Kendall’s
tau on short data (a few hundred rows) is already fast in base R, and
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) hands
small problems to [`cor()`](https://rdrr.io/r/stats/cor.html) when the
work (rows squared times pairs of columns, for Kendall) is below
`getOption("blockqr.cov_work_min", 1e5)`. For pairwise Spearman with
only a handful of columns, the R loop in base R has few pairs to visit,
so there is less to gain.
