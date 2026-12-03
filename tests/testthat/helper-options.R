# Evaluate 'code' with options 'o' set, restoring them afterwards.
with_opt <- function(o, code) {
    old <- options(o)
    on.exit(options(old))
    code
}
