# Run from the repository root with blockqr installed. Capture real R output
# and the data behind the plots. Only the generated assets ship on the site.
library(blockqr)
options(width = 70)
destination <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(dir.exists(destination))
start <- function(name, intro) {
    id <<- if (name == "home") "blockqr-explainer" else paste0("film-", name)
    script <<- file.path("pkgdown/assets", paste0(id, ".R"))
    writeLines(c(paste("#", intro), "library(blockqr)"), script)
    session <<- new.env(parent = globalenv())
    beats <<- list()
}
run <- function(code) {
    cat("\n", code, "\n", sep = "", file = script, append = TRUE)
    eval(parse(text = code), session)
}
step <- function(seconds, title, code, note) {
    cat("\n", paste0("# ", strwrap(note, 75), collapse = "\n"), "\n", code, "\n",
        sep = "", file = script, append = TRUE)
    result <- withVisible(eval(parse(text = code), session))
    out <- if (result$visible) capture.output(print(result$value)) else ""
    stopifnot(length(out) == 1L, nchar(out) <= 45)
    beats[[length(beats) + 1L]] <<- list(seconds = seconds, title = title,
                                        command = code, output = out, note = note)
    if (nzchar(out)) cat("#> ", out, "\n", sep = "", file = script, append = TRUE)
    message(code, "  ", out)
    invisible(result$value)
}
save_take <- function(data) {
    jsonlite::write_json(list(id = id, beats = beats, data = data),
                         file.path(destination, paste0(id, ".json")),
                         digits = 12, auto_unbox = TRUE)
    rm(session, envir = globalenv())
    invisible(gc())
}

start("home", "A timed correlation matrix. This run used one OpenBLAS thread on an M1 Pro.")
run('set.seed(42)
x <- matrix(rnorm(1e7), nrow = 10000)
# Give each group of 100 columns a shared signal.
signal <- matrix(rnorm(1e5), 10000)
x <- x + signal[, rep(1:10, each = 100)]')
step(5, "How long does a correlation matrix take?", "dim(x)",
     "This simulated data set has 10,000 rows and 1,000 columns.")
step(5, "How many distinct pairs is that?", "choose(ncol(x), 2)",
     "There are 499,500 pairs above the diagonal.")
run('# Median elapsed time in seconds. Run both functions on the same input.
seconds <- function(f) {
  median(replicate(3, system.time(f(x))[["elapsed"]]))
}')
base_seconds <- step(6, "Time cor() first", "seconds(cor)",
     "Time cor() three times and take the median in seconds.")
fast_seconds <- step(6, "Now change cor() to bcor()", "seconds(bcor)",
     "bcor() uses a matrix product to compute the cross-products.")
run('a <- cor(x)
b <- bcor(x)')
step(5, "How far apart are the two answers?", "max(abs(a - b))",
     "Check the largest difference across all one million entries.")
step(5, "The matrices agree to rounding", "all.equal(a, b)",
     "all.equal() returns TRUE. Timings depend on your hardware and BLAS.")
stopifnot(isTRUE(all.equal(session$a, session$b)))
save_take(with(session, list(times = c(base_seconds, fast_seconds),
                             matrix = a[seq(1, 1000, 10), seq(1, 1000, 10)],
                             other = b[seq(1, 1000, 10), seq(1, 1000, 10)])))

start("blockqr", "Predict fuel economy from car weight in mtcars.")
step(4, "Start with the 32 cars in mtcars", "nrow(mtcars)",
     "Each point is one car. Weight is measured in thousands of pounds.")
step(5, "Fit a line with blm()", "fit <- blm(mpg ~ wt, data = mtcars)",
     "Use the same formula and data arguments you would pass to lm().")
step(5, "What kind of object came back?", "class(fit)",
     "The fit has class lm. You can use the usual R methods.")
step(6, "What about a 3,000 lb car?", "car <- data.frame(wt = 3)",
     "For a 3,000 pound car, set wt to 3.")
step(6, "The model predicts 21.3 mpg", "round(predict(fit, car)[[1]], 1)",
     "predict() gives 21.3 miles per gallon. This small fit uses base R internally.")
stopifnot(round(predict(session$fit, session$car)[[1]], 1) == 21.3)
save_take(with(session, list(x = mtcars$wt, y = mtcars$mpg, beta = unname(coef(fit)))))

start("benchmarks", "Single-thread timings from the package benchmark files, in seconds.")
run('read_run <- function(machine) {
  path <- system.file("bench", "gcp", machine, "cov-1.csv",
                      package = "blockqr", mustWork = TRUE)
  d <- read.csv(path)
  subset(d, kernel == "cor" & use == "everything" & n == 10000 & p == 500)
}
arm <- read_run("arm")
x86 <- read_run("x86")')
step(5, "Where did 157× come from?", "round(arm$speedup)",
     "On the ARM server, bcor() ran 157 times as fast as cor() on one thread.")
step(6, "Look at the seconds behind the ratio", "c(arm$base_sec, arm$blas_sec)",
     "For 10,000 rows by 500 columns, the ARM times were 69.82 and 0.444 seconds.")
step(6, "Run the same comparison on x86", "c(x86$base_sec, x86$blas_sec)",
     "Both calls finished sooner on x86. Base R took just 1.224 seconds.")
step(6, "Base R spent far longer on ARM", "round(arm$base_sec / x86$base_sec)",
     "On ARM Linux, the long double sums in cor() run in software.")
step(6, "bcor() finished sooner on x86", "round(x86$speedup)",
     "The x86 speedup was only 17 times, but its bcor() call finished first.")
save_take(with(session, list(arm = c(arm$base_sec, arm$blas_sec),
                             x86 = c(x86$base_sec, x86$blas_sec))))

start("blas-openmp", "Check your R installation. Your answers may differ from the video.")
step(6, "Which BLAS does R use?", "basename(sessionInfo()$BLAS)",
     "The name contains openblas on this Mac. BLAS handles matrix arithmetic.")
step(6, "Will a large fit use blocked QR?", "bqr_use_blocked(100000, 500)",
     "TRUE means a fit with 100,000 rows and 500 columns uses blocked QR here.")
step(5, "Keep the rows, drop to 10 columns", "bqr_use_blocked(100000, 10)",
     "The narrower fit goes to base R even though OpenBLAS is available.")
step(6, "OpenMP is a separate check", ".Call(blockqr:::C_has_openmp)",
     "This build lacks OpenMP. The package’s own loops use one thread.")
step(6, "The large fit still uses blocked QR", "bqr_use_blocked(100000, 500)",
     "An optimized BLAS can speed up the fit without OpenMP in blockqr.")
stopifnot(grepl("openblas", sessionInfo()$BLAS), !.Call(blockqr:::C_has_openmp),
          bqr_use_blocked(1e5, 500), !bqr_use_blocked(1e5, 10))
save_take(list())

start("compatibility", "Check for numerical agreement when the last few digits differ.")
run('set.seed(12)
x <- matrix(rnorm(20000), 1000)
a <- cor(x)
b <- bcor(x)')
step(5, "Do the two matrices match?", "identical(a, b)",
     "identical() returns FALSE for cor(x) and bcor(x) in this run.")
step(5, "Print one entry to 17 places", 'sprintf("%.17f", a[1, 2])',
     "Start with row one, column two of the base R result.")
step(6, "Now print the same entry from bcor()", 'sprintf("%.17f", b[1, 2])',
     "The last digits can change when the two functions add terms in a different order.")
step(6, "Find the largest difference", "max(abs(a - b))",
     "The largest absolute difference in this example is below 1e-15.")
step(6, "Use all.equal() to allow for rounding", "all.equal(a, b)",
     "The matrices agree within the default tolerance.")
stopifnot(!identical(session$a, session$b), isTRUE(all.equal(session$a, session$b)),
          max(abs(session$a - session$b)) < 1e-15)
save_take(with(session, list(a = sprintf("%.17f", a[1, 2]), b = sprintf("%.17f", b[1, 2]),
                             diff = abs(a - b) * 1e16)))

start("internals", "Kendall correlation for two rankings without ties.")
run('x <- 1:8
y <- c(2, 4, 1, 3, 7, 5, 8, 6)')
step(5, "Two judges rank the same eight entries", "y",
     "Put the entries in the first judge’s order. Read the second judge’s ranks below.")
step(5, "Each crossing marks a disagreement", "choose(length(y), 2)",
     "There are 28 pairs to compare. Each crossing is one reversed pair.")
run('# A direct count for this tiny example.
reversed <- outer(y, y, ">") & upper.tri(matrix(0, 8, 8))')
step(6, "Six pairs are out of order", "sum(reversed)",
     "Six of the 28 pairs are reversed. The other 22 agree.")
step(6, "bcor() counts reversals while sorting", "sort(y)",
     "During a merge, each rank that moves left passes larger ranks. Count those passes.")
step(5, "Subtract the reversals, then divide by 28", "(22 - 6) / 28",
     "With no ties, subtract the six disagreements from 22 agreements and divide by 28.")
step(5, "Check the result in R", 'bcor(x, y, method = "kendall")',
     "bcor() gives the same value. The sort avoids checking every pair.")
stopifnot(sum(session$reversed) == 6,
          with(session, isTRUE(all.equal(bcor(x, y, method = "kendall"), 16 / 28))))
save_take(list(y = session$y))

start("ex-correlation", "Simulate the stock returns and missing histories in the article.")
run('set.seed(11)
market <- rnorm(5000, sd = .010)
sectors <- matrix(rnorm(50000, sd = .008), 5000)
beta <- runif(1000, .6, 1.4)
r <- outer(market, beta) + sectors[, rep(1:10, 100)] +
     matrix(rnorm(5e6, sd = .015), 5000)
late <- sample(1000, 300)
for (j in late) r[seq_len(sample(500:4000, 1)), j] <- NA
r[sample(length(r), 10000)] <- NA')
step(5, "Some stocks started trading late", "dim(r)",
     "There are 5,000 days and 1,000 simulated stocks. Some histories have gaps.")
step(6, "Require every stock to have a return", "sum(complete.cases(r))",
     "That leaves just 129 days out of 5,000.")
step(6, "What if we only need stocks 1 and 2?", "sum(complete.cases(r[, 1:2]))",
     "For this pair we can keep more than 2,500 days.")
step(6, "Give each pair its own set of days", 'p <- bcor(r, use = "pairwise.complete.obs")',
     "Pairwise correlation uses the days when both stocks have a return.")
run('both <- na.omit(r[, 1:2])')
step(6, "Check that pair with cor()", "all.equal(p[1, 2], cor(both)[1, 2])",
     "The entry agrees with cor() on the two overlapping histories.")
stopifnot(sum(complete.cases(session$r)) == 129, nrow(session$both) > 2500,
          isTRUE(all.equal(session$p[1, 2], cor(session$both)[1, 2])))
save_take(with(session, list(first = apply(r[, 1:10], 2, function(z) which(!is.na(z))[1]),
                             shared = nrow(both), complete = which(complete.cases(r)),
                             pair = both[1:500, ], rho = p[1, 2])))

start("ex-clustering", "Cluster 4,000 simulated customers using 100 shopping features.")
run('set.seed(11)
means <- matrix(rnorm(600, sd = .6), 6)
customers <- function(n) {
  group <- sample(6, n, replace = TRUE)
  means[group, ] + matrix(rnorm(n * 100), n)
}
# Reproduce the three samples used for timing before drawing the example.
for (n in c(2000, 4000, 6000)) invisible(customers(n))
x <- customers(4000)')
step(5, "Start with 4,000 shopping profiles", "dim(x)",
     "Each row is a simulated customer with 100 shopping measurements.")
step(5, "Measure the distance between every pair", "d <- bdist(x)",
     "bdist() computes Euclidean distances between rows.")
step(5, "Nearly eight million distances", "length(d)",
     "The dist object stores each pair once. It fits straight into hclust().")
step(6, "Join similar customers into branches", 'tree <- hclust(d, method = "ward.D2")',
     "Ward’s method builds this tree. The drawing groups the lowest branches for clarity.")
step(6, "Cut the tree into six groups", "rle(cutree(tree, 6)[tree$order])$lengths",
     "Read the six group sizes from left to right. They add up to 4,000.")
# Collapse subtrees below the last 96 leaves, preserving actual merge heights and order.
tree <- session$tree
k <- 96L
leaves <- cutree(tree, k)
coords <- numeric(nrow(tree$merge))
ys <- coords
xpos <- match(leaves, unique(leaves[tree$order]))
edges <- list()
for (i in seq_len(nrow(tree$merge))) {
    child <- tree$merge[i, ]
    xx <- ifelse(child < 0, xpos[pmax(1, -child)], coords[pmax(child, 1)])
    yy <- ifelse(child < 0, 0, ys[pmax(child, 1)])
    coords[i] <- mean(xx)
    if (i > nrow(tree$merge) - k + 1L) {
        ys[i] <- tree$height[i]
        edges[[length(edges) + 1L]] <- c(xx, yy, ys[i])
    }
}
groups <- cutree(tree, 6)[tree$order]
save_take(list(edges = do.call(rbind, edges), counts = as.vector(table(groups)),
               groups = groups[!duplicated(xpos[tree$order])],
               x = session$x[1:24, 1:60], cut = mean(tail(tree$height, 6)[1:2])))

start("large-model", "A price effect in the 300-store regression from the article.")
run('library(splines)
set.seed(42)
effect <- rnorm(300, sd = 2)
d <- data.frame(
  store = factor(sample(sprintf("s%03d", 1:300), 1e5, TRUE)),
  day = sample(365, 1e5, TRUE),
  weekday = factor(sample(c("Mon", "Tue", "Wed", "Thu", "Fri", "Sat", "Sun"), 1e5, TRUE)),
  price = runif(1e5, 1, 10)
)
d$sales <- with(d, 50 + effect[as.integer(store)] +
  5 * sin(2 * pi * day/365) - 1.5 * price + rnorm(1e5, sd = 3))
form <- sales ~ store + ns(day, df = 12) + weekday * price')
step(5, "How much do sales fall as price rises?", "nlevels(d$store)",
     "The simulation covers 300 stores. We set sales to fall by 1.5 units per price unit.")
step(5, "Account for store, season and weekday", "dim(model.matrix(form, d))",
     "The model matrix has 100,000 rows and 325 columns.")
step(5, "Fit the sales model with blm()", "fit <- blm(form, data = d)",
     "The fitted price effect can differ by weekday. Friday is the reference day.")
step(6, "Friday’s estimate is close to −1.5", 'round(coef(fit)[["price"]], 2)',
     "A one-unit increase in price predicts 1.49 fewer sales, close to the simulated 1.5.")
run('base <- lm(form, data = d)')
step(6, "Compare all 325 coefficients with lm()", "all.equal(coef(fit), coef(base))",
     "All 325 estimates agree with lm() within the default tolerance.")
stopifnot(round(coef(session$fit)[["price"]], 2) == -1.49, length(coef(session$fit)) == 325,
          isTRUE(all.equal(coef(session$fit), coef(session$base))))
save_take(with(session, list(price = d$price[1:700], sales = d$sales[1:700],
                             slopes = unname(coef(fit)[["price"]] + c(0, tail(coef(fit), 6))))))
