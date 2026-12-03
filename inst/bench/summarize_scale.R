# Combine run_scale.sh output into one CSV row per case.
# Usage: Rscript inst/bench/summarize_scale.R <outdir> <machine label> <out.csv>
args <- commandArgs(trailingOnly = TRUE)
dir <- args[1]; label <- args[2]; out <- args[3]
st <- read.table(file.path(dir, "status.txt"), col.names = c("case", "impl", "exit", "rss"))
st$exit <- as.integer(sub("exit=", "", st$exit))
st$rss_gb <- suppressWarnings(as.numeric(sub("rss_kb=", "", st$rss))) / 2^20
rd <- function(c, i) { f <- file.path(dir, sprintf("%s__%s.rds", c, i)); if (file.exists(f)) readRDS(f) }
rows <- lapply(unique(st$case), function(c) {
  b <- rd(c, "base"); k <- rd(c, "blockqr")
  s <- function(i, col) st[st$case == c & st$impl == i, col][1]
  err <- if (!is.null(b) && !is.null(k) && b$len == k$len) {
    ok <- is.finite(b$sample) & is.finite(k$sample)
    same_na <- b$nna == k$nna && identical(is.na(b$sample), is.na(k$sample))
    if (!same_na) Inf else if (!any(ok)) 0 else
      max(abs(b$sample[ok] - k$sample[ok])) / max(abs(b$sample[ok]), 1e-300)
  } else NA
  data.frame(machine = label, case = c,
             base_sec = if (is.null(b)) NA else b$sec,
             blockqr_sec = if (is.null(k)) NA else k$sec,
             speedup = if (is.null(b) || is.null(k)) NA else b$sec / k$sec,
             base_exit = s("base", "exit"), blockqr_exit = s("blockqr", "exit"),
             base_rss_gb = s("base", "rss_gb"), blockqr_rss_gb = s("blockqr", "rss_gb"),
             len = if (!is.null(k)) k$len else NA, err_rel_to_max = err)
})
r <- do.call(rbind, rows)
print(r, row.names = FALSE, digits = 3)
write.csv(r, out, row.names = FALSE)
