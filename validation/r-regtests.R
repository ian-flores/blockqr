# Run R's own tests and help-page examples twice, once as is and once with
# blockqr swapped in for the base functions it replaces (validation/shim.R),
# and compare the two outputs line by line.
#
#   Rscript validation/r-regtests.R <R source dir> <output dir> [path]
#
# <R source dir> is an unpacked R source tarball of the installed R
# version (tests/ and src/library/{base,stats}/ are used). [path] is
# blockqr.path for the shimmed run: "blocked" (default) uses blockqr's own
# kernels even on tiny inputs, "auto" is what users get.
#
# A file passes when both runs finish the same way and print the same
# output, after removing timings, memory addresses and other run-to-run
# noise. Differences are written to <output dir>/<file>.diff.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("usage: r-regtests.R <R source dir> <output dir> [path]")
rsrc <- normalizePath(args[1L])
out <- args[2L]
path <- if (length(args) >= 3L) args[3L] else "blocked"
only <- if (length(args) >= 4L) args[4L] else ""   # regex: run matching files only
dir.create(out, showWarnings = FALSE, recursive = TRUE)
out <- normalizePath(out)
shim <- normalizePath(file.path(dirname(sub("--file=", "",
    grep("^--file=", commandArgs(FALSE), value = TRUE))), "shim.R"))

# The test files that call a function blockqr replaces.
uses_target <- function(f) {
    any(grepl("\\b(cor|cov|var|dist|acf|filter|lm|glm|qr|scale|lm\\.w?fit|glm\\.fit)\\(",
              readLines(f, warn = FALSE)))
}
test_files <- c(
    list.files(file.path(rsrc, "tests"), "\\.R$", full.names = TRUE),
    list.files(file.path(rsrc, "src/library/stats/tests"), "\\.R$", full.names = TRUE))
skip <- c("internet.R", "internet2.R", "libcurl.R", "download.file.R",
          "CRANtools.R", "reg-plot.R", "reg-plot-latin1.R", "demos.R",
          "demos2.R", "PCRE.R", "reg-encodings.R")
test_files <- test_files[!basename(test_files) %in% skip]
test_files <- test_files[vapply(test_files, uses_target, NA)]

# Help-page examples: every stats page, plus base's qr and scale.
ex_dir <- file.path(out, "examples")
dir.create(ex_dir, showWarnings = FALSE)
rds <- c(list.files(file.path(rsrc, "src/library/stats/man"), "\\.Rd$", full.names = TRUE),
         file.path(rsrc, "src/library/base/man", c("qr.Rd", "scale.Rd")))
ex_files <- character()
for (rd in rds) {
    f <- file.path(ex_dir, sub("\\.Rd$", ".R", basename(rd)))
    ok <- tryCatch({
        tools::Rd2ex(tools::parse_Rd(rd, macros = file.path(R.home("share"), "Rd", "macros", "system.Rd")),
                     f, commentDontrun = TRUE, commentDonttest = FALSE)
        TRUE
    }, error = function(e) FALSE)
    if (ok && file.exists(f) && uses_target(f)) ex_files <- c(ex_files, f)
}

# Prepend the setup to a copy of the file (R --vanilla ignores profiles).
run_one <- local({
    function(file, shimmed) {
        pre <- c("options(warn = 1, width = 80, digits = 7)",
                 "invisible(pdf(NULL))",
                 if (shimmed) c(sprintf("source(%s)", deparse(shim)),
                                sprintf("invisible(blockqr_shim(%s))", deparse(path))),
                 "set.seed(1)")
        tmp <- file.path(dirname(file), paste0(".blockqr_", if (shimmed) "s_" else "p_", basename(file)))
        writeLines(c(pre, readLines(file, warn = FALSE)), tmp)
        on.exit(unlink(tmp))
        log <- tempfile(fileext = ".Rout")
        owd <- setwd(dirname(file)); on.exit(setwd(owd), add = TRUE)
        status <- system2(file.path(R.home("bin"), "R"),
                          c("--vanilla", "--no-echo", "-f", shQuote(basename(tmp))),
                          stdout = log, stderr = log,
                          env = c("LANGUAGE=en", "LC_ALL=C",
                                  sprintf("R_LIBS=%s", paste(.libPaths(), collapse = ":"))),
                          timeout = 900)
        list(status = status, lines = readLines(log, warn = FALSE))
    }
})

normalize <- function(x) {
    x <- iconv(x, "", "UTF-8", sub = "?")
    x <- gsub("<(environment|bytecode|pointer|weak reference): [^>]*>", "<\\1>", x)
    x <- gsub("0x[0-9a-f]+", "0x", x)
    x <- gsub("\\.blockqr_[sp]_", "", x)
    x[!grepl("(Time|elapsed|user  system|proc\\.time|Sys\\.time|tempdir|Rtmp|seconds)", x)]
}

files <- c(test_files, ex_files)
if (nzchar(only)) files <- files[grepl(only, basename(files))]
res <- data.frame(file = character(), kind = character(), plain = integer(),
                  shimmed = integer(), same = logical(), ndiff = integer())
for (f in files) {
    a <- run_one(f, FALSE)
    b <- run_one(f, TRUE)
    la <- normalize(a$lines); lb <- normalize(b$lines)
    same <- identical(la, lb) && identical(a$status, b$status)
    nd <- 0L
    if (!same) {
        da <- tempfile(); db <- tempfile()
        writeLines(la, da); writeLines(lb, db)
        d <- suppressWarnings(system2("diff", c("-U3", da, db), stdout = TRUE))
        nd <- sum(grepl("^[-+][^-+]", d))
        writeLines(c(sprintf("# %s: exit %s plain, %s shimmed", f, a$status, b$status), d),
                   file.path(out, paste0(basename(dirname(f)), "__", basename(f), ".diff")))
    }
    kind <- if (f %in% ex_files) "example" else "test"
    res[nrow(res) + 1L, ] <- list(basename(f), kind, as.integer(a$status),
                                  as.integer(b$status), same, nd)
    cat(sprintf("%-8s %-28s exit %d/%d %s\n", kind, basename(f), a$status, b$status,
                if (same) "same" else sprintf("DIFFERS (%d lines)", nd)))
}
write.csv(res, file.path(out, "summary.csv"), row.names = FALSE)
cat(sprintf("\n%d files: %d same, %d differ\n", nrow(res), sum(res$same), sum(!res$same)))
