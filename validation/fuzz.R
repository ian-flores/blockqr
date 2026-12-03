# Run the random differential tests (tests/testthat/test-fuzz.R) at scale.
#
#   Rscript validation/fuzz.R [cases per function] [first seed] [output.csv]
#
# Writes one row per tested function: random cases, checks, failures.
args <- commandArgs(trailingOnly = TRUE)
n <- if (length(args) >= 1L) args[1L] else "5000"
seed <- if (length(args) >= 2L) args[2L] else "1"
out <- if (length(args) >= 3L) args[3L] else NA
Sys.setenv(BLOCKQR_FUZZ_N = n, BLOCKQR_FUZZ_SEED = seed)
f <- file.path(dirname(sub("--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))),
               "..", "tests", "testthat", "test-fuzz.R")
r <- as.data.frame(testthat::test_file(normalizePath(f), package = "blockqr",
                                       load_package = "installed", reporter = "check"))
res <- data.frame(test = r$test, cases = as.integer(n), checks = r$nb, failed = r$failed,
                  seconds = round(r$real, 1))
print(res, right = FALSE)
if (!is.na(out)) write.csv(res, out, row.names = FALSE)
