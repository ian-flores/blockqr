# Run other packages' tests and help-page examples twice, as is and with
# blockqr swapped in for base R (shim.R), and compare the outputs. These
# packages call cor(), dist(), lm(), glm(), qr(), acf() and filter() in
# ways our own tests do not, and check attributes and printed output.
#
#   Rscript validation/revdep.R <output dir> [path] [packages...]
#
# Packages must be installed with their tests
# (install.packages(..., INSTALL_opts = "--install-tests")); packages
# without installed tests still have their examples run.

source(file.path((function() {
    f <- sub("--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    normalizePath(dirname(f))
})(), "compare.R"))

args <- commandArgs(trailingOnly = TRUE)
out <- args[1L]
path <- if (length(args) >= 2L) args[2L] else "blocked"
pkgs <- if (length(args) >= 3L) args[-(1:2)] else
    c("MASS", "cluster", "sandwich", "lmtest", "vegan", "zoo", "forecast",
      "psych", "coop", "tseries", "nlme", "survival", "mgcv")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
out <- normalizePath(out)
shim <- file.path(script_dir(), "shim.R")

targets <- "\\b(cor|cov|var|dist|acf|filter|lm|glm|qr|scale|lm\\.w?fit|glm\\.fit)\\("
res <- NULL
for (p in pkgs) {
    if (!requireNamespace(p, quietly = TRUE)) {
        cat("skip", p, "(not installed)\n"); next
    }
    work <- file.path(out, "work", p)
    dir.create(work, recursive = TRUE, showWarnings = FALSE)

    # installed tests: every top-level .R file (testthat.R runs the suite)
    td <- system.file("tests", package = p)
    if (nzchar(td)) {
        file.copy(list.files(td, full.names = TRUE, all.files = FALSE), work, recursive = TRUE)
        for (f in list.files(work, "\\.R$", full.names = TRUE))
            res <- rbind(res, compare_script(f, paste0(p, "__", basename(f)), out, shim, path, "test"))
    }

    # examples: one script per help page that uses a replaced function
    db <- tools::Rd_db(p)
    exd <- file.path(work, "examples"); dir.create(exd, showWarnings = FALSE)
    for (nm in names(db)) {
        f <- file.path(exd, sub("\\.Rd$", ".R", nm))
        ok <- tryCatch({
            tools::Rd2ex(db[[nm]], f, commentDontrun = TRUE, commentDonttest = FALSE)
            file.exists(f)
        }, error = function(e) FALSE)
        if (!ok) next
        code <- readLines(f, warn = FALSE)
        if (!any(grepl(targets, code))) next
        writeLines(c(sprintf("library(%s)", p), code), f)
        res <- rbind(res, compare_script(f, paste0(p, "__ex_", basename(f)), out, shim, path, "example"))
    }
}
write.csv(res, file.path(out, "summary.csv"), row.names = FALSE)
cat(sprintf("\n%d scripts: %d same, %d differ\n", nrow(res), sum(res$same), sum(!res$same)))
