# Combine benchmark CSVs into results.csv and print markdown tables.
# Usage: Rscript inst/bench/summarize.R out_dir file1.csv file2.csv ...
args <- commandArgs(trailingOnly = TRUE)
outdir <- args[1]
d <- do.call(rbind, lapply(args[-1], read.csv, stringsAsFactors = FALSE))
write.csv(d, file.path(outdir, "results.csv"), row.names = FALSE)

w <- reshape(d, idvar = c("threads", "design", "n", "p"), timevar = "method",
             direction = "wide")
names(w) <- sub("^median_sec\\.", "", names(w))
w <- w[order(w$threads, w$design, w$n, w$p), ]

fmt <- function(x, d = 2) formatC(x, format = "f", digits = d)
tab <- function(th, design) {
    s <- w[w$threads == th & w$design == design, ]
    if (!nrow(s)) return(invisible())
    cat(sprintf("\n#### threads = %s, design = %s\n\n", th, design))
    cat("| n | p | dqrdc2 (s) | bqr nb16 | bqr nb32 | bqr nb64 | dgeqp3 | .lm.fit (s) | bqr_lm_fit nb32 |\n")
    cat("|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n")
    for (i in seq_len(nrow(s))) with(s[i, ], cat(sprintf(
        "| %g | %d | %s | %sx | %sx | %sx | %sx | %s | %sx |\n", n, p,
        fmt(qr_dqrdc2, 4), fmt(qr_dqrdc2 / bqr_nb16), fmt(qr_dqrdc2 / bqr_nb32),
        fmt(qr_dqrdc2 / bqr_nb64), fmt(qr_dqrdc2 / qr_dgeqp3),
        fmt(lmfit_Cdqrls, 4), fmt(lmfit_Cdqrls / lmfit_bqr_nb32))))
}
cat("Speedup = time(base) / time(method); > 1 means faster than base.\n")
for (th in unique(w$threads)) for (de in unique(w$design)) tab(th, de)

if (all(c("1", "default") %in% w$threads)) {
    cat("\n#### Threading: time(1 thread) / time(default threads), random design\n\n")
    cat("| n | p | dqrdc2 | bqr nb32 | bqr nb64 | dgeqp3 | best bqr (MT) vs dqrdc2 (1T) |\n")
    cat("|---:|---:|---:|---:|---:|---:|---:|\n")
    a <- w[w$threads == "1" & w$design == "random", ]
    b <- w[w$threads == "default" & w$design == "random", ]
    m <- merge(a, b, by = c("n", "p"), suffixes = c(".1", ".N"))
    m <- m[order(m$n, m$p), ]
    for (i in seq_len(nrow(m))) with(m[i, ], cat(sprintf(
        "| %g | %d | %sx | %sx | %sx | %sx | %sx |\n", n, p,
        fmt(qr_dqrdc2.1 / qr_dqrdc2.N), fmt(bqr_nb32.1 / bqr_nb32.N),
        fmt(bqr_nb64.1 / bqr_nb64.N), fmt(qr_dgeqp3.1 / qr_dgeqp3.N),
        fmt(qr_dqrdc2.1 / min(bqr_nb16.N, bqr_nb32.N, bqr_nb64.N)))))
}
