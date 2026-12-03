# Line coverage of the R and C code by the test suite (covr; the C code is
# instrumented with gcov). Lists the lines no test reaches.
#
#   Rscript validation/coverage.R [output dir]
out <- commandArgs(trailingOnly = TRUE)[1L]
if (is.na(out)) out <- "coverage"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
cov <- covr::package_coverage(type = "tests", quiet = TRUE, clean = TRUE)
df <- covr::tally_coverage(cov, by = "line")
byfile <- aggregate(cbind(lines = 1, covered = value > 0) ~ filename, df, sum)
byfile$pct <- round(100 * byfile$covered / byfile$lines, 1)
print(byfile[order(byfile$pct), ], row.names = FALSE)
cat(sprintf("\noverall: %.1f%% of %d lines\n", 100 * sum(byfile$covered) / sum(byfile$lines),
            sum(byfile$lines)))
zero <- covr::zero_coverage(cov)
write.csv(zero[, c("filename", "functions", "line")], file.path(out, "uncovered.csv"),
          row.names = FALSE)
write.csv(byfile, file.path(out, "by-file.csv"), row.names = FALSE)
