# Helpers shared by the exported functions.

# Validate a 'path' argument. Errors name the user's call (the function
# that called .check_path()), not this helper. Unique abbreviations are
# accepted, as match.arg() did.
.check_path <- function(path, call = sys.call(-1L))
{
    choices <- c("auto", "blocked", "base")
    i <- if (is.character(path) && length(path) == 1L && !is.na(path))
        pmatch(path, choices) else NA_integer_
    if (is.na(i))
        stop(errorCondition(
            "'path' must be \"auto\", \"blocked\" or \"base\" (see option blockqr.path)",
            call = call))
    choices[[i]]
}

# With options(blockqr.verbose = TRUE), report which code a call with
# path = "auto" ran. The check is one comparison and one getOption() call,
# so it costs nothing measurable when the option is off.
.route <- function(path, who, route)
{
    if (identical(path, "auto") && isTRUE(getOption("blockqr.verbose")))
        .route_message(who, route)
    invisible(NULL)
}

.route_message <- function(who, route)
{
    msg <- paste0(who, ": ", route)
    # glm() calls the least-squares step once per IRLS iteration: report a
    # route once per fit, by marking the fitting function's own frame
    # (which goes away with the fit, so nothing is kept alive here).
    frame <- .route_frame()
    if (!is.null(frame)) {
        if (identical(get0(".blockqr_route", envir = frame, inherits = FALSE), msg))
            return(invisible(NULL))
        assign(".blockqr_route", msg, envir = frame)
    }
    message(msg)
}

# The frame of the outermost model-fitting function on the stack, if any
# (blm(), bqr_glm.fit(), bqr_lm.fit(), bqr_lm.wfit()); used to name the
# function the user called and to report a glm() fit once.
.fit_functions <- function()
    list(blm = blm, bqr_glm.fit = bqr_glm.fit, bqr_lm.fit = bqr_lm.fit,
         bqr_lm.wfit = bqr_lm.wfit)

.route_caller <- function()
{
    fns <- .fit_functions()
    for (i in seq_len(sys.nframe())) {
        f <- sys.function(i)
        for (nm in names(fns))
            if (identical(f, fns[[nm]]))
                return(list(name = nm, frame = sys.frame(i), call = sys.call(i)))
    }
    NULL
}

.route_frame <- function()
{
    caller <- .route_caller()
    if (is.null(caller)) NULL else caller$frame
}

# Read a numeric tuning option (a cutoff), checking that it is a single
# number (Inf allowed, to switch a fast path off). Errors carry no call:
# the option, not the function the user called, is at fault.
.opt_num <- function(name, default)
{
    v <- getOption(name, default)
    if (!is.numeric(v) || length(v) != 1L || is.na(v))
        stop(errorCondition(sprintf("option '%s' must be a single number", name),
                            call = NULL))
    v
}
