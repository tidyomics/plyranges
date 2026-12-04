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


set_dots_unnamed <- function(...) {
  dots <- rlang::enquos(...)
  quos_set_env(dots)
}

set_dots_named <- function(...) {
  dots <- rlang::enquos(..., .named = TRUE)
  quos_set_env(dots)
}
