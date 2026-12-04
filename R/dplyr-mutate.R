# PPA grouped mutate speedup, 2025
check_colnames <- function(col_names) {
  if (any(col_names %in% "")) {
    stop("mutate must have name-variable pairs as input", call. = FALSE)
  }
  return(invisible(NULL))
}


mutate_mcols <- function(.data, .mutated) {
  all_cols <- names(.mutated)
  only_mcols <- !(all_cols %in%
                    c("start", "end", "width", "seqnames", "strand"))
  .mutated <- .mutated[only_mcols]
  update_cols <- all_cols[only_mcols]

  matches_mcols <- match(update_cols, names(mcols(.data)))
  idx_mcols <- !is.na(matches_mcols)

  if (any(idx_mcols)) {
    mcols(.data)[matches_mcols[idx_mcols]] <- .mutated[idx_mcols]
  }

  if (!all(idx_mcols)) {
    mcol_list <- c(as.list(mcols(.data)), .mutated[!idx_mcols])
    nm <- names(mcol_list)
    mcols(.data) <- S4Vectors::DataFrame(mcol_list)
    names(mcols(.data)) <- nm
  }
  .data
}

# PPA grouped mutate speedup, 2025
mutate_mcols_grp <- function(.data, dots) {

  grps <- dplyr::group_vars(.data)
  df <- as.data.frame(dplyr::ungroup(.data))
  cols <- mutate_cols_grp(df, dots, .data, grps)
  if (is.null(cols)) {
    # dplyr's grouped mutate
    df <- dplyr::group_by(df, !!!rlang::syms(grps))
    df <- dplyr::ungroup(dplyr::mutate(df, !!!dots))
  } else {
    df <- dplyr::mutate(dplyr::as_tibble(df), !!!cols)
  }

  core <- c("start", "end", "width", "seqnames", "strand")
  df <- dplyr::select(df, -tidyselect::any_of(core))
  mcols(.data) <- as(df, "DataFrame")

  return(.data)
}

# Pure base functions: they compute their value from their arguments alone.
# They draw no random numbers, look up no names and have no side effects, so
# a quosure that calls only these gives the same result as a closure of its
# columns as in dplyr's mask, and running it a second time is safe.  Each
# entry promises that, also under S4 dispatch, so keep the list small.
mutate_pure_funs <- list(
  base::`+`, base::`-`, base::`*`, base::`/`, base::`^`, base::`%%`,
  base::`%/%`, base::`==`, base::`!=`, base::`<`, base::`>`, base::`<=`,
  base::`>=`, base::`&`, base::`|`, base::`!`, base::`(`, base::`[`,
  base::c, base::abs, base::sqrt, base::exp, base::log, base::log2,
  base::log10, base::round, base::floor, base::ceiling, base::trunc,
  base::sum, base::mean, base::min, base::max, base::length,
  stats::median, stats::sd, stats::var, base::cumsum, base::rev,
  base::is.na, base::ifelse, base::pmin, base::pmax, base::seq_len,
  base::seq_along, base::as.integer, base::as.numeric, base::as.double,
  base::as.character, base::as.logical, base::nchar, base::paste,
  base::paste0
)

# Can grouped mutate evaluate `quo` as a closure of the columns `cols`?
# Only when it uses no pronoun or n() and calls only mutate_pure_funs (an S4
# generic counts as its default method).  Any other quosure needs dplyr's
# mask: glue() and get() look names up, runif() draws random numbers.
mutate_quo_is_pure <- function(quo, cols) {
  if (is.null(rlang::quo_get_expr(quo))) return(FALSE)
  if (!rlang::quo_is_symbolic(quo)) return(TRUE)
  refs <- quo_refs(quo, c(mask_pronouns, cols))
  !any(refs$vars %in% mask_pronouns) &&
    refs_only(refs, mutate_pure_funs, generics = TRUE)
}

# Grouped mutate on the shared partition (group_partition()), computed as
# dplyr's grouped mutate computes it. Each quosure becomes a function of the
# columns of `df` it names. The function is called once per group on those
# columns chopped by the partition, with the groups in dplyr's order (sorted
# keys), and the results are combined as dplyr does: size 1 or the group
# size, recycled, and unchopped into row order by list_unchop(), which casts
# them to their common type. Later quosures see the columns made by earlier
# ones. Returns the new columns in order, or NULL to leave the call to dplyr.
# The check comes before any evaluation: a quosure that is not pure
# (mutate_quo_is_pure()) or an NA group index sends the whole call to dplyr.
# After evaluation, a result of another size, a warning or an error also
# sends it to dplyr, which then gives its own error or warning. Every
# quosure is pure, so that second run gives the same values.
#' @importFrom vctrs vec_chop vec_slice vec_recycle
#' @importFrom vctrs list_sizes list_unchop
mutate_cols_grp <- function(df, dots, .data, grps) {
  gi <- as.integer(.data@group_indices)
  if (length(gi) == 0L || anyNA(gi) ||
      isTRUE(getOption("dplyr.legacy_locale"))) {
    return(NULL)
  }
  cols_seen <- names(df)
  for (i in seq_along(dots)) {
    if (!mutate_quo_is_pure(dots[[i]], cols_seen)) return(NULL)
    cols_seen <- union(cols_seen, names(dots)[i])
  }
  tryCatch({
    p <- group_partition(.data)
    width <- IRanges::width(p$part)
    # dplyr evaluates and combines the groups in the order of their keys
    first <- p$ord[IRanges::start(p$part)]
    eo <- do.call(order, c(unname(as.list(df[first, grps, drop = FALSE])),
                           method = "radix"))
    sizes <- width[eo]
    n <- nrow(df)
    # perm lists the rows group by group in that order; inv undoes it
    perm <- p$ord[seq_len(n) - rep(cumsum(sizes) - sizes -
                                     IRanges::start(p$part)[eo] + 1L, sizes)]
    inv <- integer(n)
    inv[perm] <- seq_len(n)
    chop <- function(col) vec_chop(vec_slice(col, perm), sizes = sizes)
    cols <- as.list(df)
    out <- vector("list", length(dots))
    names(out) <- names(dots)
    for (i in seq_along(dots)) {
      quo <- dots[[i]]
      expr <- rlang::quo_get_expr(quo)
      if (!rlang::quo_is_symbolic(quo)) {
        value <- vec_recycle(expr, n)
      } else if (is.symbol(expr) && as.character(expr) %in% names(cols)) {
        value <- cols[[as.character(expr)]]
      } else {
        args <- intersect(all.names(expr), names(cols))
        formals <- rep(alist(x = ), length(args))
        names(formals) <- args
        fn <- rlang::new_function(formals, expr, rlang::quo_get_env(quo))
        if (length(args)) {
          chunks <- .mapply(fn, lapply(cols[args], chop), NULL)
        } else {
          chunks <- lapply(eo, function(g) fn())
        }
        chunk_sizes <- list_sizes(chunks)
        if (any(chunk_sizes != sizes & chunk_sizes != 1L)) return(NULL)
        if (length(chunks) == 1L) {
          value <- vec_recycle(chunks[[1L]], n)
        } else if (all(chunk_sizes == 1L)) {
          # one value a group: recycled by row
          value <- list_unchop(chunks)
          value <- vec_slice(value, order(eo)[gi])
        } else {
          short <- which(chunk_sizes != sizes)
          chunks[short] <- Map(vec_recycle, chunks[short], sizes[short])
          value <- vec_slice(list_unchop(chunks), inv)
        }
      }
      cols[[names(dots)[i]]] <- value
      out[i] <- list(value)
    }
    out
  }, warning = function(w) NULL, error = function(e) NULL)
}



#' @importFrom methods selectMethod
mutate_core <- function(.data, .mutated) {
  all_cols <- names(.mutated)
  core_cols <- all_cols[all_cols %in%
                           c("start", "end", "width", "seqnames", "strand")]
  if (length(core_cols == 0)) {
    .data
  }

  for (col in core_cols) {
    modifier <- match.fun(paste0("set_", col))
    .data <- modifier(.data, .mutated[[col]])
  }
  .data
}


mutate_rng <- function(.data, dots) {
  col_names <- names(dots)
  check_colnames(col_names)

  overscope <- overscope_ranges(.data)
  .mutated <- overscope_eval_update(overscope, dots)
  .data <- mutate_core(.data, .mutated)
  mutate_mcols(.data, .mutated)
}

# idea could simply dispatch to summarise here, and store
# list columns, if the length is smaller then we can repeat,
# otherwise we try to expand
mutate_grp <- function(.data, dots) {

  inx <- .group_rows(.data)
  rng <- unname(S4Vectors::split(.data@delegate, .data@group_indices))
  rng <- S4Vectors::endoapply(rng, function(x) {
    mutate_rng(x, dots)
  })

  rng <- unlist(rng)[BiocGenerics::order(unlist(inx))]
  new(class(.data),
      delegate = rng,
      group_keys =  .data@group_keys,
      group_indices = .data@group_indices,
      n = .data@n )
}
#' Modify a Ranges object
#'
#' @param .data a `Ranges` object
#' @param ... Pairs of name-value expressions. The name-value pairs can either
#' create new metadata columns or modify existing ones.
#'
#' @importFrom dplyr mutate
#' @rdname mutate-ranges
#' @return a Ranges object
#' @method mutate Ranges
#'
#' @examples
#' df <- data.frame(start = 1:10,
#'                  width = 5,
#'                  seqnames = "seq1",
#'                  strand = sample(c("+", "-", "*"), 10, replace = TRUE),
#'                  gc = runif(10))
#' rng <- as_granges(df)
#'
#' # mutate adds new columns
#' rng %>%
#'     mutate(avg_gc = mean(gc), row_id = 1:n())
#' # can also compute on newly created columns
#' rng %>%
#'     mutate(score = gc * width, score2 = score + 1)
#' # group by partitions the data and computes within each group
#' rng %>%
#'     group_by(strand) %>%
#'     mutate(avg_gc = mean(gc), row_id = 1:n())
#'
#' # mutate can be used in conjuction with anchoring to resize ranges
#' rng %>%
#'     mutate(width = 10)
#' # by default width modfication fixes by start
#' rng %>%
#'     anchor_start() %>%
#'     mutate(width = 10)
#' # fix by end or midpoint
#' rng %>%
#'     anchor_end() %>%
#'     mutate(width = width + 1)
#' rng %>%
#'     anchor_center() %>%
#'     mutate(width = width + 1)
#' # anchoring by strand
#' rng %>%
#'     anchor_3p() %>%
#'     mutate(width = width * 2)
#' rng %>%
#'     anchor_5p() %>%
#'     mutate(width = width * 2)
#' @export
mutate.Ranges <- function(.data, ...) {
  dots <- set_dots_named(...)
  mutate_rng(.data, dots)
}

#' @method mutate AnchoredIntegerRanges
#' @export
mutate.AnchoredIntegerRanges <- mutate.Ranges

#' @method mutate AnchoredGenomicRanges
#' @export
mutate.AnchoredGenomicRanges <- mutate.Ranges

#' @method mutate DelegatingGenomicRanges
#' @export
mutate.DelegatingGenomicRanges <- function(.data, ...) {
  dots <- set_dots_named(...)
  delegate <- .data@delegate
  .data@delegate <- mutate_rng(delegate, dots)
  return(.data)
}

#' @method mutate DelegatingIntegerRanges
#' @export
mutate.DelegatingIntegerRanges <- mutate.DelegatingGenomicRanges

#' @method mutate GroupedGenomicRanges
#' @export
mutate.GroupedGenomicRanges <- function(.data, ...) {

  dots <- set_dots_named(...)
  check_colnames(names(dots))
  out <- mutate_grouped(.data, dots)
  # as in dplyr, a mutate of a grouping column recomputes the groups after
  # the call, so the group keys and indices match the columns.  A change to
  # one core column can move another (width moves end), so a mutate of any
  # core column also regroups when the ranges are grouped by a core column.
  gvars <- group_vars(.data)
  core <- c("start", "end", "width", "seqnames", "strand")
  if (any(names(dots) %in% gvars) ||
      (any(gvars %in% core) && any(names(dots) %in% core))) {
    out <- group_by(out@delegate, !!!groups(.data))
  }
  out
}

mutate_grouped <- function(.data, dots) {
  core_cols <- names(dots) %in% c("start", "end", "width", "seqnames", "strand")

  # if any S4 columns in mcols use plyranges group mutate
  if (any(sapply(mcols(.data), isS4))) {
    message(
      paste0("metadata contains S4 columns, using lapply group operations.\n",
             "removing S4 columns will speed up group operations.")
    )
    return(mutate_grp(.data, dots))
  }
  # PPA grouped mutate speedup, 2025
  # if mutating core columns, call plyranges group for those
  if(any(core_cols)) {
    .data <- mutate_grp(.data, dots[core_cols])
  }
  # if only core columns in call, return object
  if(all(core_cols)) {
    return(.data)
  } else {
    # use vanilla dplyr group operations on metadata
    mutate_mcols_grp(.data, dots[!core_cols])
  }
}

#' @method mutate GroupedIntegerRanges
#' @export
mutate.GroupedIntegerRanges <- mutate.GroupedGenomicRanges
