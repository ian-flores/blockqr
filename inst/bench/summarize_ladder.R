# Combine run_ladder.sh output into one CSV row per task, row count and
# thread setting.
# Usage: Rscript inst/bench/summarize_ladder.R <outdir> <out.csv>
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("usage: summarize_ladder.R <outdir> <out.csv>")
dir <- args[1]; out <- args[2]
st <- read.table(file.path(dir, "status.txt"), fill = TRUE,
                 col.names = c("task", "rows", "impl", "threads", "status"))
st <- st[st$task != "done", ]
st$rows <- as.numeric(st$rows)
rd <- function(task, n, impl, th) {
    f <- file.path(dir, sprintf("%s__%.0f__%s__%s.rds", task, n, impl, th))
    if (file.exists(f)) readRDS(f)
}
status <- function(task, n, impl, th) {
    s <- st$status[st$task == task & st$rows == n & st$impl == impl &
                   st$threads == th]
    if (length(s)) s[1] else "skipped"   # a smaller size already failed
}
grid <- expand.grid(rows = 10^(3:8), task = unique(st$task),
                    threads = unique(st$threads), stringsAsFactors = FALSE)
rows <- lapply(seq_len(nrow(grid)), function(i) {
    task <- grid$task[i]; n <- grid$rows[i]; th <- grid$threads[i]
    b <- rd(task, n, "base", th); k <- rd(task, n, "blockqr", th)
    err <- if (!is.null(b) && !is.null(k) && b$len == k$len) {
        ok <- is.finite(b$sample) & is.finite(k$sample)
        if (!identical(is.na(b$sample), is.na(k$sample))) Inf
        else if (!any(ok)) 0
        else max(abs(b$sample[ok] - k$sample[ok])) / max(abs(b$sample[ok]), 1e-300)
    } else NA
    data.frame(threads = th, task = task, rows = n,
               cols = if (!is.null(k)) k$cols else if (!is.null(b)) b$cols else NA,
               base_sec = if (is.null(b)) NA else b$sec,
               blockqr_sec = if (is.null(k)) NA else k$sec,
               speedup = if (is.null(b) || is.null(k)) NA else b$sec / k$sec,
               base_status = status(task, n, "base", th),
               blockqr_status = status(task, n, "blockqr", th),
               err_rel_to_max = err)
})
r <- do.call(rbind, rows)
print(r, row.names = FALSE, digits = 3)
write.csv(r, out, row.names = FALSE)
