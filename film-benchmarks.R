# Single-thread timings from the package benchmark files, in seconds.
library(blockqr)

read_run <- function(machine) {
  path <- system.file("bench", "gcp", machine, "cov-1.csv",
                      package = "blockqr", mustWork = TRUE)
  d <- read.csv(path)
  subset(d, kernel == "cor" & use == "everything" & n == 10000 & p == 500)
}
arm <- read_run("arm")
x86 <- read_run("x86")

# On the ARM server, bcor() ran 157 times as fast as cor() on one thread.
round(arm$speedup)
#> [1] 157

# For 10,000 rows by 500 columns, the ARM times were 69.82 and 0.444
# seconds.
c(arm$base_sec, arm$blas_sec)
#> [1] 69.820  0.444

# Both calls finished sooner on x86. Base R took just 1.224 seconds.
c(x86$base_sec, x86$blas_sec)
#> [1] 1.22400 0.07125

# On ARM Linux, the long double sums in cor() run in software.
round(arm$base_sec / x86$base_sec)
#> [1] 57

# The x86 speedup was only 17 times, but its bcor() call finished first.
round(x86$speedup)
#> [1] 17
