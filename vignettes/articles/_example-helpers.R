# Shared helpers for the example articles. Sourced with
# source("_example-helpers.R") from an article chunk (knitr runs in
# vignettes/articles). Files starting with "_" are not rendered by pkgdown.

ex_pal <- list(bg = "#fbf6ec", ink = "#2b1f12", muted = "#6b5a45",
               grid = "#e8dcc4", base = "#b8a68a", fast = "#9c3d2a",
               accent = "#2a6aa8", gold = "#b8860b")

# Median elapsed seconds of `times` evaluations of expr (evaluated in the
# caller's frame). Keeps the last value in attr(, "value").
ex_time <- function(expr, times = 3) {
    e <- substitute(expr); env <- parent.frame()
    val <- NULL
    t <- vapply(seq_len(times), function(i) {
        system.time(val <<- eval(e, env), gcFirst = TRUE)[["elapsed"]]
    }, 0)
    structure(stats::median(t), value = val)
}

ex_fmt_s <- function(v) ifelse(v >= 10, sprintf("%.0f s", v),
                        ifelse(v >= 0.1, sprintf("%.2f s", v),
                               sprintf("%.0f ms", 1000 * v)))
ex_fmt_x <- function(v) ifelse(v >= 10, sprintf("%.0fx", v), sprintf("%.1fx", v))

# Paired horizontal bars: base R vs blockqr time for each case.
# d: data.frame(case, base, fast) in seconds. Labels each pair with speedup.
ex_time_chart <- function(d, title = NULL, fast_label = "blockqr",
                          base_label = "base R") {
    p <- ex_pal
    op <- graphics::par(bg = p$bg, col.axis = p$muted, col.lab = p$ink,
                        fg = p$muted, las = 1, cex.axis = 0.85,
                        mar = c(4, max(8, max(nchar(d$case)) * 0.55), 2.6, 5))
    on.exit(graphics::par(op))
    k <- nrow(d)
    m <- rbind(d$fast, d$base)
    xmax <- max(m) * 1.08
    bp <- graphics::barplot(m, beside = TRUE, horiz = TRUE, names.arg = d$case,
                            col = c(p$fast, p$base), border = NA,
                            xlim = c(0, xmax), axes = FALSE, space = c(0.15, 0.7))
    graphics::abline(v = pretty(c(0, xmax)), col = p$grid)
    graphics::barplot(m, beside = TRUE, horiz = TRUE, names.arg = d$case,
                      col = c(p$fast, p$base), border = NA, add = TRUE,
                      axes = FALSE, space = c(0.15, 0.7))
    graphics::axis(1, at = pretty(c(0, xmax)), lwd = 0, lwd.ticks = 0)
    graphics::mtext("seconds (lower is faster)", side = 1, line = 2.4,
                    col = p$ink, cex = 0.85)
    graphics::text(d$base, bp[2, ], ex_fmt_x(d$base / d$fast), pos = 4,
                   xpd = TRUE, col = p$ink, font = 2, cex = 0.9)
    if (!is.null(title)) graphics::title(title, adj = 0, col.main = p$ink,
                                         font.main = 2, cex.main = 1)
    graphics::legend("bottomright", inset = c(0, 1), xpd = TRUE, horiz = TRUE,
                     bty = "n", cex = 0.85, text.col = p$ink,
                     legend = c(base_label, fast_label), fill = c(p$base, p$fast),
                     border = NA)
}

# Speedup vs a size variable, one line per group, log-log.
# d: data.frame(x, speedup, group). Draws a dashed 1x reference line.
ex_speedup_chart <- function(d, xlab, title = NULL, ylab = "speedup vs base R",
                             cols = NULL) {
    p <- ex_pal
    groups <- unique(as.character(d$group))
    if (is.null(cols))
        cols <- stats::setNames(c(p$fast, p$accent, p$gold, p$muted)[seq_along(groups)], groups)
    op <- graphics::par(bg = p$bg, col.axis = p$muted, col.lab = p$ink,
                        fg = p$muted, las = 1, cex.axis = 0.85,
                        mar = c(4.2, 4.6, if (length(groups) > 2) 4.4 else 3.2, 1))
    on.exit(graphics::par(op))
    yr <- range(c(1, d$speedup)); yr <- c(yr[1] / 1.2, yr[2] * 1.2)
    yat <- c(0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000)
    yat <- yat[yat >= yr[1] & yat <= yr[2]]
    xat <- sort(unique(d$x))
    graphics::plot(NA, xlim = range(xat), ylim = yr, log = "xy", axes = FALSE,
                   xlab = xlab, ylab = ylab)
    graphics::abline(h = yat, v = xat, col = p$grid)
    graphics::abline(h = 1, col = p$ink, lty = 2, lwd = 1.5)
    graphics::axis(1, at = xat, labels = format(xat, big.mark = ",", scientific = FALSE, trim = TRUE),
                   lwd = 0, lwd.ticks = 0, gap.axis = 0)
    graphics::axis(2, at = yat, labels = paste0(yat, "x"), lwd = 0, lwd.ticks = 0)
    for (g in groups) {
        s <- d[as.character(d$group) == g, ]; s <- s[order(s$x), ]
        graphics::lines(s$x, s$speedup, col = cols[[g]], lwd = 2)
        graphics::points(s$x, s$speedup, pch = 21, bg = cols[[g]], col = p$bg,
                         cex = 1.3, lwd = 1.5)
    }
    if (!is.null(title)) graphics::title(title, adj = 0,
                                         line = if (length(groups) > 2) 3.2 else 2,
                                         col.main = p$ink, font.main = 2, cex.main = 1)
    nleg <- length(groups) + 1L
    graphics::legend("topleft", inset = c(0, if (nleg > 3) -0.2 else -0.12),
                     xpd = TRUE, ncol = if (nleg > 3) ceiling(nleg / 2) else nleg,
                     bty = "n", cex = 0.85, text.col = p$ink,
                     legend = c(groups, "1x = same as base R"),
                     col = c(unname(cols[groups]), p$ink),
                     lty = c(rep(1, length(groups)), 2), lwd = c(rep(2, length(groups)), 1.5))
}
