# this enables the use of `::` so we can dispatch on the
# right generics

#' @importFrom methods getGeneric getGenerics
bioc_generics <- function(pkgs = c("BiocGenerics", "IRanges", "S4Vectors")) {
  pkgs <- lapply(pkgs, asNamespace)
  generics <-  getGenerics(pkgs)
  fn <- mapply(getGeneric,
               f = generics@.Data,
               package = generics@package,
               SIMPLIFY = FALSE)
  Filter(function(x) {
    fun = try(x@default, silent = TRUE)
    if (is(fun, "try-error")) FALSE
    !is.primitive(fun)
  },
  fn)
}

# the generics of loaded namespaces do not change within a session, so
# compute them once, on first use
.generics_cache <- new.env(parent = emptyenv())

cached_bioc_generics <- function() {
  if (is.null(.generics_cache$generics)) {
    .generics_cache$generics <- bioc_generics()
  }
  .generics_cache$generics
}

# bind the generics to a child env, so a quosure has access to them
scope_plyranges <- function(env, generics) {
  # the generics that some environment from env upwards binds (exists()
  # inherits), less those bound in the global env
  gnames <- names(generics)
  nms <- gnames[vapply(gnames, exists, logical(1), envir = env)]
  nms <- setdiff(nms, rlang::env_names(rlang::global_env()))
  generics <- generics[nms]

  child <- rlang::child_env(env, !!!generics)
  child
}

# Given a set of quosures bind the generics as a child environment
quos_set_env <- function(quos, generics = cached_bioc_generics()) {
  for (i in seq_along(quos)) {
    quos[[i]] <- rlang::quo_set_env(
      quos[[i]],
      env = scope_plyranges(rlang::quo_get_env(quos[[i]]), generics)
    )
  }
  quos
}


# What a quosure's expression refers to, found in one walk over it.  The
# verbs ask their own questions of the result: whether slice positions are
# the same in every group, whether mutate needs dplyr's mask, and so on.
#
# `names` are the names a data mask binds (columns, pronouns, n).  The
# result lists:
# - vars: the names in `names` that the expression uses, as symbols or as
#   call heads.  These are not looked up.
# - funs: the function object of each other call head, as the quosure's
#   environment resolves it.  A `pkg::fn` head resolves in pkg.  Verbs
#   compare these by identity, so a user's own `c` or `max` never passes
#   for base's.
# - opaque: TRUE when a call head does not resolve to a function, or is
#   neither a name nor `pkg::fn`.
quo_refs <- function(quo, names) {
  refs <- expr_refs(rlang::quo_get_expr(quo), names, rlang::quo_get_env(quo))
  refs$vars <- unique(refs$vars)
  refs
}

no_refs <- list(vars = character(0), funs = list(), opaque = FALSE)

merge_refs <- function(a, b) {
  list(vars = c(a$vars, b$vars), funs = c(a$funs, b$funs),
       opaque = a$opaque || b$opaque)
}

# The refs of one expression, as quo_refs() describes them, unmerged.
expr_refs <- function(x, names, env) {
  walk_args <- function(args) {
    args <- as.list(args)
    keep <- !vapply(seq_along(args), function(j) rlang::is_missing(args[[j]]),
                    logical(1))
    Reduce(merge_refs,
           lapply(args[keep], expr_refs, names = names, env = env), no_refs)
  }
  if (is.symbol(x)) {
    nm <- as.character(x)
    if (nm %in% names) return(list(vars = nm, funs = list(), opaque = FALSE))
    return(no_refs)
  }
  # the formals of a function(): walk their defaults
  if (is.pairlist(x)) return(walk_args(x))
  if (!is.call(x)) return(no_refs)
  head <- x[[1L]]
  if (is.symbol(head) && as.character(head) %in% names) {
    own <- list(vars = as.character(head), funs = list(), opaque = FALSE)
  } else {
    fn <- resolve_head(head, env)
    if (is.null(fn)) {
      own <- if (is.call(head)) expr_refs(head, names, env) else no_refs
      own$opaque <- TRUE
    } else {
      own <- list(vars = character(0), funs = list(fn), opaque = FALSE)
    }
  }
  merge_refs(own, walk_args(x[-1L]))
}

# The function a call head names in `env`, or NULL.
resolve_head <- function(head, env) {
  if (is.symbol(head)) {
    return(get0(as.character(head), envir = env, mode = "function"))
  }
  if (is.call(head) && length(head) == 3L &&
      (identical(head[[1L]], quote(`::`)) ||
       identical(head[[1L]], quote(`:::`)))) {
    pkg <- as.character(head[[2L]])
    nm <- as.character(head[[3L]])
    fn <- tryCatch(get(nm, envir = asNamespace(pkg), mode = "function"),
                   error = function(e) NULL)
    return(fn)
  }
  NULL
}

# Does the expression call only `funs`?  It compares function objects by
# identity.  An S4 generic counts as its default method, so base functions
# that Bioconductor makes generic (mean, paste) still match.
refs_only <- function(refs, funs) {
  fns <- lapply(refs$funs, generic_default)
  !refs$opaque && all(vapply(fns, fun_in, logical(1), funs = funs))
}

# Pure base functions: they compute their value from their arguments alone.
# They draw no random numbers, look up no names and have no side effects, so
# a quosure that calls only these and uses no name the data mask binds gives
# the same result wherever a verb evaluates it, and running it a second time
# is safe.  Each entry promises that, also under S4 dispatch, so keep the
# list small.  The import makes R CMD check count stats as used, because it
# does not look at `::` calls outside function bodies.
#' @importFrom stats median sd var
#' @noRd
pure_funs <- list(
  base::`+`, base::`-`, base::`*`, base::`/`, base::`^`, base::`%%`,
  base::`%/%`, base::`==`, base::`!=`, base::`<`, base::`>`, base::`<=`,
  base::`>=`, base::`&`, base::`|`, base::`!`, base::`(`, base::`[`,
  base::`[[`, base::`:`, base::c, base::abs, base::sqrt, base::exp,
  base::log, base::log2, base::log10, base::round, base::floor, base::ceiling, base::trunc,
  base::sum, base::mean, base::min, base::max, base::length,
  stats::median, stats::sd, stats::var, base::cumsum, base::rev,
  base::is.na, base::ifelse, base::pmin, base::pmax, base::seq_len,
  base::seq_along, base::seq.int, base::rep, base::rep_len, base::integer,
  base::numeric, base::as.integer, base::as.numeric, base::as.double,
  base::as.character, base::as.logical, base::nchar, base::paste,
  base::paste0
)

# Is `quo` pure?  It calls only pure_funs, and of the names a data mask
# binds (`names`) it uses only those in `allowed`.
quo_is_pure <- function(quo, names, allowed = character(0)) {
  refs <- quo_refs(quo, names)
  all(refs$vars %in% allowed) && refs_only(refs, pure_funs)
}

generic_default <- function(fn) {
  if (methods::is(fn, "genericFunction") &&
      methods::is(fn@default, "function")) {
    return(fn@default@.Data)
  }
  fn
}

fun_in <- function(fn, funs) {
  any(vapply(funs, identical, logical(1), fn))
}

# Names that every data mask binds besides the columns: the pronouns,
# rlang's mask marker, the formula operator and n().
mask_pronouns <- c(".data", ".env", ".top_env", ".__tidyeval_data_mask__.",
                   "~", "n")

# The names that plyranges' data mask over `rng` binds: its columns, the
# core range variables, n() and the pronouns.
mask_names <- function(rng) {
  enclos <- emptyenv()
  env <- as.env(rng[integer(0)], enclos)
  nms <- mask_pronouns
  while (!identical(env, enclos)) {
    nms <- c(nms, ls(env, all.names = TRUE))
    env <- parent.env(env)
  }
  unique(nms)
}

set_dots_unnamed <- function(...) {
  dots <- rlang::enquos(...)
  quos_set_env(dots)
}

set_dots_named <- function(...) {
  dots <- rlang::enquos(..., .named = TRUE)
  quos_set_env(dots)
}
