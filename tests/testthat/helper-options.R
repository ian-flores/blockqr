# Evaluate 'code' with options 'o' set, restoring them afterwards.
with_opt <- function(o, code) {
    old <- options(o)
    on.exit(options(old))
    code
}

# Thread counts for the threading tests: CRAN allows at most two cores.
test_thread_counts <- if (identical(Sys.getenv("NOT_CRAN"), "true"))
    c(1L, 2L, 3L, 8L) else c(1L, 2L)
