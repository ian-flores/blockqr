#' Use blockqr everywhere, without changing any code
#'
#' `blockqr_enable()` replaces the base R functions that `blockqr` speeds
#' up with `blockqr`'s versions, for the rest of the session. Your own
#' code and every installed package that calls `lm()`, `cor()`, `dist()`
#' and the others then get the fast versions without being edited.
#' `blockqr_disable()` puts the originals back.
#'
#' @details
#' The functions replaced, in the `stats` and `base` namespaces:
#'
#' | base R | replaced by |
#' |---|---|
#' | `lm()`, `lm.fit()`, `lm.wfit()` | [blm()], [bqr_lm.fit()], [bqr_lm.wfit()] |
#' | `glm.fit()` (so also `glm()`) | [bqr_glm.fit()] |
#' | `qr()` on a matrix | [bqr()] |
#' | `cor()`, `cov()`, `var()` | [bcor()], [bcov()], [bvar()] |
#' | `dist()` | [bdist()] |
#' | `scale()` on a matrix | [bscale()] |
#' | `acf()` | [bacf()] |
#' | `filter()` (`stats::filter()`, not `dplyr::filter()`) | [bfilter()] |
#'
#' Each replacement takes the same arguments as the original and evaluates
#' the same call, so results, printed calls, warnings and errors read as
#' they did before. A call with an argument `blockqr` does not have, such
#' as `qr(x, LAPACK = TRUE)`, goes to the original. As always, small
#' inputs are handed to base R (see option `blockqr.path` in
#' [blockqr-package]).
#'
#' The results are the ones the `b` functions give when called directly:
#' the same as base R's up to rounding in the last digits, with the
#' exceptions listed on the
#' [Compatibility](https://ian-flores.github.io/blockqr/articles/compatibility.html)
#' page.
#'
#' @section What is and is not covered:
#' Packages that are already loaded keep their own reference to a function
#' they import by name (`importFrom(stats, cor)`). `blockqr_enable()`
#' updates those references too, and `blockqr_disable()` restores them.
#' Packages loaded later pick up the replacements by themselves.
#'
#' Not covered: a copy of a function that some code saved earlier
#' (`f <- stats::cor`), and compiled code that calls R's C routines
#' directly.
#'
#' The switch lasts until `blockqr_disable()` or the end of the session.
#' To have it on in every session, add `blockqr::blockqr_enable()` to
#' your `.Rprofile`.
#'
#' @param quiet If `FALSE` (the default), say what was replaced.
#' @return `blockqr_enable()` and `blockqr_disable()` return, invisibly,
#'   the names of the functions replaced or restored. `blockqr_enabled()`
#'   returns `TRUE` or `FALSE`.
#' @examples
#' x <- matrix(rnorm(2000 * 20), nrow = 2000)
#' before <- cor(x)
#'
#' blockqr_enable()
#' blockqr_enabled()
#' after <- cor(x)          # runs bcor()
#' all.equal(before, after)
#' blockqr_disable()
#' @export
blockqr_enable <- function(quiet = FALSE)
{
    if (!blockqr_enabled()) {
        for (t in .swap_targets) .swap_one(t[[1L]], t[[2L]], t[[3L]])
        .swap_imports(.swap$orig, .swap$new)
    } else {
        # catch up packages loaded since, in case they hold an original
        .swap_imports(.swap$orig, .swap$new)
    }
    if (!quiet)
        message("blockqr is on for: ",
                paste(sub("\\.default$", "", sub(".*::", "", names(.swap$orig))),
                      collapse = ", "),
                ". Turn it off with blockqr_disable().")
    invisible(names(.swap$orig))
}

#' @rdname blockqr_enable
#' @export
blockqr_disable <- function()
{
    done <- names(.swap$orig)
    if (!length(done)) return(invisible(character()))
    .swap_imports(.swap$new, .swap$orig)
    for (key in done) {
        at <- strsplit(key, "::", fixed = TRUE)[[1L]]
        .swap_put(at[[1L]], at[[2L]], .swap$orig[[key]])
    }
    .swap$orig <- list()
    .swap$new <- list()
    invisible(done)
}

#' @rdname blockqr_enable
#' @export
blockqr_enabled <- function() length(.swap$orig) > 0L

# State: the original functions, their replacements, and a flag that is
# TRUE while a blockqr function runs (see .swap_one()).
#
# Two optional functions let validation/shim.R watch the replacements
# without building its own:
#   on_call(key)                     before a replacement runs blockqr
#   on_value(key, call, value, base) after it has; base() runs the
#                                    original on the same arguments
#                                    (see .swap_one() for how)
# 'key' is "pkg::name", 'call' the call as the caller wrote it.
.swap <- new.env(parent = emptyenv())
.swap$busy <- FALSE
.swap$orig <- list()
.swap$new <- list()
.swap$on_call <- NULL
.swap$on_value <- NULL

.swap_targets <- list(
    list("stats", "lm",       "blm"),
    list("stats", "lm.fit",   "bqr_lm.fit"),
    list("stats", "lm.wfit",  "bqr_lm.wfit"),
    list("stats", "glm.fit",  "bqr_glm.fit"),
    list("base",  "qr.default",    "bqr"),
    list("stats", "cor",      "bcor"),
    list("stats", "cov",      "bcov"),
    list("stats", "var",      "bvar"),
    list("stats", "dist",     "bdist"),
    list("base",  "scale.default", "bscale"),
    list("stats", "acf",      "bacf"),
    list("stats", "filter",   "bfilter"))

# Build the replacement for pkg::name and install it. The replacement has
# the original's formals and environment, and evaluates the caller's own
# call with blockqr's function in place of the original, in the caller's
# frame, so non-standard evaluation (acf()'s series name, lm()'s model
# frame) works as before. While a blockqr function runs, every
# replacement passes straight to its original, so blockqr's own fallbacks
# to base R do not come back here.
.swap_one <- function(pkg, name, fast)
{
    orig <- get(name, envir = asNamespace(pkg))
    key <- paste0(pkg, "::", name)
    fast_fun <- get(fast, envir = asNamespace("blockqr"))
    fast_args <- names(formals(fast_fun))
    f <- function() NULL
    formals(f) <- formals(orig)
    body(f) <- bquote({
        mc <- match.call()
        uc <- sys.call()
        e <- .(.swap)
        use_fast <- !e$busy
        s3 <- .(name %in% c("qr.default", "scale.default"))
        if (use_fast) {
            given <- setdiff(names(mc)[-1L], "")
            if (.(name) == "qr.default" && "LAPACK" %in% given) {
                if (isTRUE(LAPACK)) use_fast <- FALSE
                else mc$LAPACK <- NULL
                given <- setdiff(given, "LAPACK")
            }
            if (!all(given %in% .(fast_args)) && !("..." %in% .(fast_args)))
                use_fast <- FALSE
        }
        # Methods reached through S3 dispatch (qr.default, scale.default)
        # get arguments the generic has already evaluated: pass those
        # values, to blockqr's function or to the original, so that an
        # argument like matrix(rnorm(n)) is not evaluated a second time.
        if (s3) {
            for (a in intersect(names(mc)[-1L], names(formals(sys.function()))))
                if (a != "...") mc[[a]] <- as.name(a)
            where <- environment()
        } else where <- parent.frame()
        if (!use_fast) {
            mc[[1L]] <- .(orig)
            return(eval(mc, where))
        }
        if (is.function(e$on_call)) e$on_call(.(key))
        # for on_value's base(): the state of the random number generator
        # before the arguments are evaluated
        seed0 <- if (is.function(e$on_value) && !s3)
            get0(".Random.seed", envir = globalenv(), inherits = FALSE)
        e$busy <- TRUE
        on.exit(e$busy <- FALSE)
        fn0 <- mc[[1L]]
        mo <- mc
        mo[[1L]] <- .(orig)
        mc[[1L]] <- .(fast_fun)
        # blockqr's functions record their own name in calls: put back
        # the caller's, in a result's $call or "call" attribute and in
        # warnings and errors
        ours <- function(cl) is.call(cl) && (is.function(cl[[1L]]) ||
            deparse(cl[[1L]])[1L] %in% c(.(fast), paste0("blockqr::", .(fast))) ||
            # a condition raised in C: by blockqr's function, or by an
            # original it fell back to (see 'if (!use_fast)' above)
            identical(cl, quote(eval(mc, where))))
        fix_value <- function(cl) { if (ours(cl)) cl[[1L]] <- fn0; cl }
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
        if (is.function(e$on_value)) {
            # The original, run on the same arguments. For qr() and
            # scale() those are the values this frame already holds. For
            # the others, whose call is evaluated in the caller's frame,
            # the argument expressions are evaluated again, starting from
            # the random number state the first evaluation started from,
            # so that rnorm(n) gives the same numbers; the state is then
            # put back to where blockqr's call left it. Any other side
            # effect of an argument expression does happen twice.
            base <- if (s3) function() eval(mo, where) else function() {
                g <- globalenv()
                seed1 <- get0(".Random.seed", envir = g, inherits = FALSE)
                put <- function(seed) if (!is.null(seed))
                    assign(".Random.seed", seed, envir = g)
                else if (exists(".Random.seed", envir = g, inherits = FALSE))
                    rm(".Random.seed", envir = g)
                on.exit(put(seed1))
                put(seed0)
                eval(mo, where)
            }
            e$on_value(.(key), uc, v, base)
        }
        if (is.list(v) && !is.null(v$call)) v$call <- fix_value(v$call)
        if (!is.null(attr(v, "call"))) attr(v, "call") <- fix_value(attr(v, "call"))
        if (res$visible) v else invisible(v)
    })
    environment(f) <- environment(orig)
    .swap$orig[[key]] <- orig
    .swap$new[[key]] <- f
    .swap_put(pkg, name, f)
}

# Set pkg::name in its namespace and, where it is visible, on the search
# path.
.swap_put <- function(pkg, name, value)
{
    .swap_bind(asNamespace(pkg), name, value)
    if (pkg == "base") {
        .swap_bind(baseenv(), name, value)
        # base's registry of S3 methods looks a method up by name the
        # first time it is dispatched and keeps what it found: if qr() or
        # scale() has already been called in this session, the registry
        # holds the original and dispatch would keep using it
        reg <- get(".__S3MethodsTable__.", envir = baseenv())
        if (exists(name, envir = reg, inherits = FALSE))
            .swap_bind(reg, name, value)
    }
    else if (paste0("package:", pkg) %in% search())
        .swap_bind(as.environment(paste0("package:", pkg)), name, value)
}

.swap_bind <- function(env, name, value)
{
    locked <- bindingIsLocked(name, env)
    if (locked) unlockBinding(name, env)
    assign(name, value, envir = env)
    if (locked) lockBinding(name, env)
}

# A loaded package that imports a function by name holds its own
# reference to it: point every reference to a function in 'from' at the
# matching function in 'to'. blockqr's own imports are left alone.
.swap_imports <- function(from, to)
{
    nms <- unique(sub(".*::", "", names(from)))
    for (p in setdiff(loadedNamespaces(), c("base", "blockqr"))) {
        imp <- parent.env(asNamespace(p))
        if (!identical(attr(imp, "name"), paste0("imports:", p))) next
        for (nm in nms) {
            cur <- get0(nm, envir = imp, inherits = FALSE)
            if (!is.function(cur)) next
            for (key in names(from))
                if (identical(cur, from[[key]])) {
                    .swap_bind(imp, nm, to[[key]])
                    break
                }
        }
    }
    invisible(NULL)
}

# Leave nothing behind that points into an unloaded namespace.
.onUnload <- function(libpath) blockqr_disable()
