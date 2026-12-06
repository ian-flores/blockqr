# Swap blockqr's functions in for the base R functions they replace, in
# the base and stats namespaces, so that any code (R's own regression
# tests, other packages' test suites) runs through blockqr unchanged.
#
#   source("validation/shim.R"); blockqr_shim()
#
# Each replacement keeps the original's formals and evaluates the same
# call, with the same argument expressions, in the caller's frame, so
# non-standard evaluation (acf's series name, lm's model frame) behaves as
# before. A call with an argument blockqr does not accept (qr(LAPACK =
# TRUE), say) goes to the original. While a blockqr function runs, every
# shim passes straight through to the original, so blockqr's own fallbacks
# to base R do not loop. options(blockqr.path = "blocked") makes blockqr
# use its own kernels even for small inputs, where it would normally hand
# them to base R.
#
# blockqr_shim_log() counts how often each replacement ran.

.shim <- new.env()
.shim$busy <- FALSE
.shim$calls <- list()
.shim$orig <- list()
.shim$mismatch <- list()

blockqr_shim <- function(path = "blocked")
{
    suppressPackageStartupMessages(library(blockqr))
    options(blockqr.path = path)
    targets <- list(
        list("stats", "cor",      "bcor"),
        list("stats", "cov",      "bcov"),
        list("stats", "var",      "bvar"),
        list("stats", "dist",     "bdist"),
        list("stats", "acf",      "bacf"),
        list("stats", "filter",   "bfilter"),
        list("stats", "lm",       "blm"),
        list("stats", "lm.fit",   "bqr_lm.fit"),
        list("stats", "lm.wfit",  "bqr_lm.wfit"),
        list("stats", "glm.fit",  "bqr_glm.fit"),
        list("base",  "qr.default",    "bqr"),
        list("base",  "scale.default", "bscale"))
    for (t in targets) shim_one(t[[1]], t[[2]], t[[3]])
    invisible(names(.shim$orig))
}

shim_one <- function(pkg, name, fast)
{
    ns <- asNamespace(pkg)
    orig <- get(name, envir = ns)
    key <- paste0(pkg, "::", name)
    .shim$orig[[key]] <- orig
    .shim$calls[[key]] <- 0L
    fast_fun <- getExportedValue("blockqr", fast)
    fast_args <- names(formals(fast_fun))
    f <- function() NULL
    formals(f) <- formals(orig)
    body(f) <- bquote({
        mc <- match.call()
        uc <- sys.call()
        e <- get(".shim", envir = .(environment(blockqr_shim)))
        use_fast <- !e$busy
        if (use_fast) {
            given <- setdiff(names(mc)[-1L], "")
            if (.(name) == "qr.default" && "LAPACK" %in% given) {
                if (isTRUE(eval(mc$LAPACK, parent.frame()))) use_fast <- FALSE
                else mc$LAPACK <- NULL
                given <- setdiff(given, "LAPACK")
            }
            if (!all(given %in% .(fast_args)) && !("..." %in% .(fast_args)))
                use_fast <- FALSE
        }
        if (!use_fast) {
            mc[[1L]] <- e$orig[[.(key)]]
            return(eval(mc, parent.frame()))
        }
        e$calls[[.(key)]] <- e$calls[[.(key)]] + 1L
        e$busy <- TRUE
        on.exit(e$busy <- FALSE)
        fn0 <- mc[[1L]]
        mc[[1L]] <- .(fast_fun)
        # blockqr's functions record their own name in calls: put back
        # the caller's, as match.call() spells it in a result's $call or
        # "call" (lm() stores that form), as written in a condition
        ours <- function(cl) is.call(cl) && (is.function(cl[[1L]]) ||
            deparse(cl[[1L]])[1L] %in% c(.(fast), paste0("blockqr::", .(fast))) ||
            identical(cl, quote(eval(mc, parent.frame()))))
        fix_value <- function(cl) { if (ours(cl)) cl[[1L]] <- fn0; cl }
        # Methods reached through S3 dispatch (qr.default, scale.default)
        # get arguments the generic has already evaluated: pass those
        # values, so that an argument like matrix(rnorm(n)) is not
        # evaluated a second time (which would also shift the random
        # number stream).
        if (.(name %in% c("qr.default", "scale.default"))) {
            frm <- environment()
            for (a in intersect(names(mc)[-1L], names(formals(sys.function()))))
                if (a != "...") mc[[a]] <- as.name(a)
            where <- frm
        } else where <- parent.frame()
        res <- withVisible(withCallingHandlers(eval(mc, where),
            error = function(c) {
                if (ours(conditionCall(c))) { c$call <- uc; stop(c) }
            },
            warning = function(c) {
                if (ours(conditionCall(c))) {
                    c$call <- uc; warning(c); invokeRestart("muffleWarning")
                }
            }))
        v <- res$value
        # compare mode: also run base R and record calls whose values differ
        if (isTRUE(getOption("blockqr_shim.compare"))) {
            # run the original on the values the shim already has (forcing
            # each argument once), never re-evaluating the expressions
            mo <- mc; mo[[1L]] <- e$orig[[.(key)]]
            for (a in intersect(names(mo)[-1L], names(formals(sys.function()))))
                if (a != "...") mo[[a]] <- as.name(a)
            ov <- tryCatch(suppressWarnings(eval(mo, environment())), error = function(err) err)
            num <- function(z) if (inherits(z, "qr")) c(z$rank, z$pivot) else
                if (is.list(z)) unlist(z[intersect(names(z),
                c("coefficients", "residuals", "acf", "fitted.values"))]) else as.vector(z)
            d <- tryCatch({
                a <- num(ov); b <- num(v)
                if (!is.numeric(a) || length(a) != length(b)) NA_real_
                else max(abs(a - b) / pmax(abs(a), 1e-300), na.rm = TRUE)
            }, error = function(err) NA_real_, warning = function(w) NA_real_)
            if (is.na(d) || d > getOption("blockqr_shim.tol", 1e-10))
                e$mismatch[[length(e$mismatch) + 1L]] <- list(
                    fun = .(key), call = paste(deparse(uc), collapse = " "), maxrel = d,
                    dims = "")
        }
        if (is.list(v) && !is.null(v$call)) v$call <- fix_value(v$call)
        if (!is.null(attr(v, "call"))) attr(v, "call") <- fix_value(attr(v, "call"))
        if (res$visible) v else invisible(v)
    })
    environment(f) <- environment(orig)
    replace_binding(ns, name, f)
    if (pkg == "base") {
        replace_binding(baseenv(), name, f)
        # base's S3 registry keeps the method it found the first time a
        # generic was dispatched: if qr() or scale() ran before the shim
        # was installed, replace that entry too
        reg <- get(".__S3MethodsTable__.", envir = baseenv())
        if (exists(name, envir = reg, inherits = FALSE))
            replace_binding(reg, name, f)
    }
    else if (paste0("package:", pkg) %in% search())
        replace_binding(as.environment(paste0("package:", pkg)), name, f)
}

replace_binding <- function(env, name, value)
{
    locked <- bindingIsLocked(name, env)
    if (locked) unlockBinding(name, env)
    assign(name, value, envir = env)
    if (locked) lockBinding(name, env)
}

blockqr_shim_log <- function()
    unlist(.shim$calls)

# With options(blockqr_shim.compare = TRUE), the calls whose results
# differed from base R's by more than getOption("blockqr_shim.tol", 1e-10)
# (relative, elementwise).
blockqr_shim_mismatches <- function()
    do.call(rbind, lapply(.shim$mismatch, as.data.frame))
