# blockqr_enable() swaps the base R functions for blockqr's; every test
# puts them back. Calls are written stats::cor(), not stats::cor(): test code
# runs inside blockqr's namespace, whose own imports are never switched.
local_enabled <- function(env = parent.frame()) {
    blockqr_enable(quiet = TRUE)
    do.call(on.exit, list(quote(blockqr::blockqr_disable()), add = TRUE), envir = env)
}
swapped <- list(stats = c("lm", "lm.fit", "lm.wfit", "glm.fit", "cor", "cov",
                          "var", "dist", "acf", "filter"),
                base = c("qr.default", "scale.default"))
originals <- function() unlist(lapply(names(swapped), function(p)
    setNames(lapply(swapped[[p]], get, envir = asNamespace(p)),
             paste0(p, "::", swapped[[p]]))), recursive = FALSE)

test_that("enable replaces every function and disable restores it", {
    before <- originals()
    expect_false(blockqr_enabled())
    expect_message(on <- blockqr_enable(), "blockqr is on for: lm, ")
    on.exit(blockqr_disable())
    expect_true(blockqr_enabled())
    expect_setequal(on, names(before))
    during <- originals()
    for (k in names(before)) expect_false(identical(before[[k]], during[[k]]), label = k)
    expect_identical(get("cor", "package:stats"), stats::cor)
    expect_identical(formals(stats::lm), formals(before[["stats::lm"]]))
    expect_setequal(blockqr_disable(), names(before))
    expect_false(blockqr_enabled())
    expect_identical(originals(), before)
    expect_identical(get("cor", "package:stats"), before[["stats::cor"]])
    expect_identical(blockqr_disable(), character())
})

test_that("enabling twice is harmless", {
    before <- originals()
    blockqr_enable(quiet = TRUE); blockqr_enable(quiet = TRUE)
    blockqr_disable()
    expect_identical(originals(), before)
})

test_that("the replaced functions run blockqr's code", {
    x <- matrix(rnorm(200), 20)
    local_enabled()
    # only blockqr's functions read this option
    with_opt(list(blockqr.path = "nonsense"), {
        expect_error(stats::cor(x), "'path' must be")
        expect_error(stats::dist(x), "'path' must be")
        expect_error(scale(x), "'path' must be")
        expect_error(qr(x), "'path' must be")
        expect_error(stats::acf(x[, 1], plot = FALSE), "'path' must be")
        expect_error(stats::filter(x[, 1], rep(1, 3)), "'path' must be")
    })
})

test_that("results match base R, with base R's calls", {
    set.seed(1)
    d <- data.frame(y = rnorm(60), a = rnorm(60), g = gl(3, 20))
    d$z <- as.numeric(d$y + d$a > 0)
    x <- matrix(rnorm(60 * 6), 60); x[3, 2] <- NA
    s <- cumsum(rnorm(200))
    run <- function() list(
        lm = stats::lm(y ~ a + g, data = d),
        slm = summary(stats::lm(y ~ a + g, data = d))$coefficients,
        glm = stats::glm(z ~ a + g, data = d, family = binomial()),
        lmfit = stats::lm.fit(cbind(1, d$a), d$y),
        qr = qr(x[-3, ]),
        cor = stats::cor(x, use = "pairwise.complete.obs"),
        cov = stats::cov(x[-3, ]), var = stats::var(x[-3, 1]),
        dist = stats::dist(x[-3, ]), scale = scale(x),
        acf = stats::acf(s, lag.max = 20, plot = FALSE),
        filter = stats::filter(s, rep(1 / 5, 5)))
    base <- run()
    local_enabled()
    fast <- run()
    for (k in names(base))
        expect_equal(fast[[k]], base[[k]], tolerance = 1e-10, label = k)
    expect_identical(fast$lm$call, base$lm$call)
    expect_identical(fast$glm$call, base$glm$call)
    expect_identical(fast$acf$series, base$acf$series)
    expect_identical(attributes(fast$scale), attributes(base$scale))
})

test_that("arguments blockqr does not have go to base R", {
    x <- matrix(rnorm(40), 10)
    base <- qr(x, LAPACK = TRUE)
    local_enabled()
    expect_identical(qr(x, LAPACK = TRUE), base)
    expect_equal(qr(x, LAPACK = FALSE), bqr(x))
})

test_that("errors and warnings read as base R's", {
    cond <- function() list(
        e = tryCatch(stats::cor(matrix(1:4, 2), "a"), error = identity),
        e2 = tryCatch(stats::dist(matrix(1:4, 2), method = "nope"), error = identity),
        w = tryCatch(stats::cor(cbind(1:5, 1)), warning = identity))
    base <- cond()
    local_enabled()
    fast <- cond()
    expect_s3_class(fast$w, "warning")
    for (k in names(base)) {
        expect_identical(conditionMessage(fast[[k]]), conditionMessage(base[[k]]), label = k)
        expect_identical(conditionCall(fast[[k]]), conditionCall(base[[k]]), label = k)
    }
})

test_that("loaded packages' imports are switched and restored", {
    held <- function(funs) {
        n <- 0L
        for (p in setdiff(loadedNamespaces(), c("base", "blockqr"))) {
            imp <- parent.env(asNamespace(p))
            if (!identical(attr(imp, "name"), paste0("imports:", p))) next
            for (nm in unique(sub(".*::", "", names(funs)))) {
                cur <- get0(nm, envir = imp, inherits = FALSE)
                for (f in funs) if (identical(cur, f)) n <- n + 1L
            }
        }
        n
    }
    before <- originals()
    blockqr_enable(quiet = TRUE)
    on.exit(blockqr_disable())
    during <- originals()
    expect_identical(held(before), 0L)
    blockqr_disable()
    expect_identical(held(during), 0L)
})

test_that("qr() and scale() are switched even if already called this session", {
    x <- matrix(rnorm(200), 20)
    # dispatching once fixes the method in base's S3 registry
    invisible(qr(x)); invisible(scale(x))
    f <- function(x) list(qr(x), scale(x))
    environment(f) <- asNamespace("utils")
    base <- f(x)
    local_enabled()
    expect_equal(f(x), base, tolerance = 1e-10)
    g <- function(x) qr(x); h <- function(x) scale(x)
    environment(g) <- environment(h) <- asNamespace("utils")
    with_opt(list(blockqr.path = "nonsense"), {
        expect_error(g(x), "'path' must be")
        expect_error(h(x), "'path' must be")
    })
    blockqr_disable()
    expect_identical(f(x), base)
})

test_that("on_call and on_value let validation/shim.R watch the replacements", {
    seen <- new.env()
    seen$keys <- character(); seen$vals <- list()
    .swap$on_call <- function(key) seen$keys <- c(seen$keys, key)
    .swap$on_value <- function(key, call, value, base)
        seen$vals[[length(seen$vals) + 1L]] <- list(key = key, call = call,
                                                    value = value, base = base())
    on.exit({ .swap$on_call <- NULL; .swap$on_value <- NULL }, add = TRUE)
    local_enabled()
    n <- 0L
    x <- function() { n <<- n + 1L; matrix(rnorm(300), 30) }
    m <- x(); n <- 0L
    f <- function() list(stats::cor(m), qr(x()))
    environment(f) <- list2env(list(x = x, m = m), parent = asNamespace("utils"))
    with_opt(list(blockqr.path = "blocked"), out <- f())
    expect_identical(seen$keys, c("stats::cor", "base::qr.default"))
    # qr()'s argument was evaluated once, though base() ran the original too
    expect_identical(n, 1L)
    # a call that goes to the original is not reported
    invisible(qr(x(), LAPACK = TRUE))
    expect_identical(length(seen$keys), 2L)
    expect_identical(seen$vals[[1L]]$call, quote(stats::cor(m)))
    expect_identical(seen$vals[[1L]]$value, out[[1L]])
    expect_equal(seen$vals[[1L]]$base, out[[1L]], tolerance = 1e-12)
    expect_s3_class(seen$vals[[2L]]$base, "qr")
    expect_identical(seen$vals[[2L]]$base$pivot, out[[2L]]$pivot)
    # a call that fails is still counted
    expect_error(f2 <- stats::cor("a"))
    expect_identical(length(seen$keys), 3L)
    expect_identical(length(seen$vals), 2L)
})

test_that("a warning from base R's C code, reached through a fallback, names the caller's call", {
    m2 <- rbind(x = c(0, 0, 1, 1, 1, Inf), y = c(1, 0, 1, 1, 0, 1))
    local_enabled()
    for (p in c("auto", "blocked")) {
        w <- with_opt(list(blockqr.path = p),
                      tryCatch(stats::dist(m2, method = "binary"), warning = identity))
        expect_s3_class(w, "warning")
        expect_identical(conditionCall(w), quote(stats::dist(m2, method = "binary")), label = p)
    }
})

test_that("a call that goes to the original evaluates its arguments once", {
    n <- 0L
    x <- function() { n <<- n + 1L; matrix(rnorm(300), 30) }
    lap <- function() { n <<- n + 100L; TRUE }
    f <- function() list(qr(x(), LAPACK = lap()), qr(x(), LAPACK = FALSE), scale(x()))
    environment(f) <- list2env(list(x = x, lap = lap), parent = asNamespace("utils"))
    set.seed(11); base <- f(); n <- 0L
    local_enabled()
    set.seed(11); on <- f()
    expect_identical(n, 103L)
    # the same random numbers reached the same functions
    expect_identical(on[[1L]], base[[1L]])
    expect_equal(on[[2L]], base[[2L]], tolerance = 1e-10)
    expect_equal(on[[3L]], base[[3L]], tolerance = 1e-10)
    # also while a blockqr function runs (every replacement then passes
    # straight to its original)
    .swap$busy <- TRUE; on.exit(.swap$busy <- FALSE, add = TRUE)
    n <- 0L; set.seed(11); busy <- f()
    expect_identical(n, 103L)
    expect_identical(busy, base)
})

test_that("on_value's base() sees the same random arguments and leaves the stream alone", {
    got <- new.env()
    .swap$on_value <- function(key, call, value, base) got$base <- base()
    on.exit(.swap$on_value <- NULL, add = TRUE)
    local_enabled()
    set.seed(5)
    v <- with_opt(list(blockqr.path = "blocked"), stats::cor(matrix(rnorm(400), 40)))
    after <- runif(1)
    expect_equal(got$base, v, tolerance = 1e-12)
    set.seed(5); m <- matrix(rnorm(400), 40)
    expect_identical(runif(1), after)
    expect_equal(v, cor(m), tolerance = 1e-12)
})

# A real package that imports replaced functions by name: MASS has
# importFrom(stats, lm.wfit, glm.fit, ...); rlm() calls lm.wfit() and
# glm.nb() calls glm.fit().
mass_calls <- function() {
    seen <- character()
    .swap$on_call <- function(key) seen <<- c(seen, key)
    on.exit(.swap$on_call <- NULL)
    old <- options(blockqr.path = "blocked"); on.exit(options(old), add = TRUE)
    r <- MASS::rlm(stack.loss ~ ., datasets::stackloss)
    g <- suppressWarnings(MASS::glm.nb(Days ~ Sex + Age, data = MASS::quine))
    list(seen = unique(seen), rlm = coef(r), nb = coef(g), rlm_call = r$call)
}
mass_imports <- function() {
    imp <- parent.env(asNamespace("MASS"))
    mget(c("lm.wfit", "glm.fit"), envir = imp)
}

test_that("a package loaded after blockqr_enable() uses blockqr, and is restored", {
    skip_if_not_installed("MASS")
    if ("MASS" %in% loadedNamespaces())
        tryCatch(unloadNamespace("MASS"), error = function(e) NULL)
    skip_if("MASS" %in% loadedNamespaces(), "MASS is loaded and in use")
    before <- originals()
    local_enabled()
    during <- originals()
    loadNamespace("MASS")
    expect_identical(mass_imports(),
                     list(lm.wfit = during[["stats::lm.wfit"]],
                          glm.fit = during[["stats::glm.fit"]]))
    on <- mass_calls()
    expect_true(all(c("stats::lm.wfit", "stats::glm.fit") %in% on$seen))
    expect_identical(on$rlm_call, quote(rlm(formula = stack.loss ~ ., data = datasets::stackloss)))
    blockqr_disable()
    expect_identical(mass_imports(),
                     list(lm.wfit = before[["stats::lm.wfit"]],
                          glm.fit = before[["stats::glm.fit"]]))
    off <- mass_calls()
    expect_identical(off$seen, character())
    expect_equal(on$rlm, off$rlm, tolerance = 1e-8)
    expect_equal(on$nb, off$nb, tolerance = 1e-8)
})

test_that("a package loaded before blockqr_enable() uses blockqr, and is restored", {
    skip_if_not_installed("MASS")
    expect_false(blockqr_enabled())
    loadNamespace("MASS")
    before <- originals()
    expect_identical(mass_imports(),
                     list(lm.wfit = before[["stats::lm.wfit"]],
                          glm.fit = before[["stats::glm.fit"]]))
    off <- mass_calls()
    expect_identical(off$seen, character())
    local_enabled()
    during <- originals()
    expect_identical(mass_imports(),
                     list(lm.wfit = during[["stats::lm.wfit"]],
                          glm.fit = during[["stats::glm.fit"]]))
    on <- mass_calls()
    expect_true(all(c("stats::lm.wfit", "stats::glm.fit") %in% on$seen))
    expect_equal(on$rlm, off$rlm, tolerance = 1e-8)
    expect_equal(on$nb, off$nb, tolerance = 1e-8)
    blockqr_disable()
    expect_identical(mass_imports(),
                     list(lm.wfit = before[["stats::lm.wfit"]],
                          glm.fit = before[["stats::glm.fit"]]))
})

test_that("what blockqr_enable() does not cover: a copy saved earlier", {
    saved <- stats::cor
    local_enabled()
    seen <- character()
    .swap$on_call <- function(key) seen <<- c(seen, key)
    on.exit(.swap$on_call <- NULL, add = TRUE)
    x <- matrix(rnorm(300), 30)
    with_opt(list(blockqr.path = "blocked"), {
        a <- saved(x)                  # the original: not switched
        expect_identical(seen, character())
        b <- stats::cor(x)             # looked up now: switched
        expect_identical(seen, "stats::cor")
    })
    expect_equal(a, b, tolerance = 1e-12)
})
