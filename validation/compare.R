# Shared by r-regtests.R and revdep.R: run an R script twice in fresh R
# processes, once as is and once with blockqr swapped in for base R
# (shim.R), and compare the two outputs.

# Runs 'file' in its own directory with setup lines prepended. 'shim' is
# the path to shim.R; 'path' the blockqr.path for the shimmed run.
run_script <- function(file, shimmed, shim, path = "blocked", timeout = 900) {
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
                      env = c("LANGUAGE=en", "LC_ALL=C", "NOT_CRAN=true",
                              sprintf("R_LIBS=%s", paste(.libPaths(), collapse = ":"))),
                      timeout = timeout)
    list(status = status, lines = readLines(log, warn = FALSE))
}

# Remove run-to-run noise: timings, addresses, temporary paths.
normalize_output <- function(x) {
    x <- iconv(x, "", "UTF-8", sub = "?")
    x <- gsub("<(environment|bytecode|pointer|weak reference): [^>]*>", "<\\1>", x)
    x <- gsub("0x[0-9a-f]+", "0x", x)
    x <- gsub("\\.blockqr_[sp]_", "", x)
    x <- gsub("\\[[0-9.]+ ?m?s\\]", "[time]", x)                # testthat timings
    x[!grepl("(Time|elapsed|user  system|proc\\.time|Sys\\.time|tempdir|Rtmp|seconds|Duration)", x)]
}

# Run both ways; write <out>/<label>.diff when they differ. Returns a row.
compare_script <- function(file, label, out, shim, path = "blocked", kind = "test") {
    a <- run_script(file, FALSE, shim, path)
    b <- run_script(file, TRUE, shim, path)
    la <- normalize_output(a$lines); lb <- normalize_output(b$lines)
    same <- identical(la, lb) && identical(a$status, b$status)
    nd <- 0L
    if (!same) {
        da <- tempfile(); db <- tempfile()
        writeLines(la, da); writeLines(lb, db)
        d <- suppressWarnings(system2("diff", c("-U3", da, db), stdout = TRUE))
        nd <- sum(grepl("^[-+][^-+]", d))
        writeLines(c(sprintf("# %s: exit %s plain, %s shimmed", file, a$status, b$status), d),
                   file.path(out, paste0(label, ".diff")))
    }
    cat(sprintf("%-8s %-40s exit %d/%d %s\n", kind, label, a$status, b$status,
                if (same) "same" else sprintf("DIFFERS (%d lines)", nd)))
    data.frame(file = label, kind = kind, plain = as.integer(a$status),
               shimmed = as.integer(b$status), same = same, ndiff = nd)
}

# The shim.R next to the running script.
script_dir <- function() {
    f <- sub("--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    normalizePath(dirname(f))
}
