generate_slice <- function(.data, dots) {
  os <- overscope_ranges(.data)
  inx <- overscope_eval_update(os, dots, bind_envir = FALSE)
  check_num <- vapply(inx, is.numeric, logical(1))
  
  if (any(!check_num)) {
    stop("slice condition does not evaluate to an integer or numeric vector")
  }
  inx
}

#' Choose ranges by their position
#' 
#' @description
#' The `slice` family of functions let you select ranges by position.  They
#' follow the same conventions as their dplyr counterparts for data frames:
#'
#' * `slice()` selects ranges by explicit integer position.
#' * `slice_head()` / `slice_tail()` select the first or last ranges.
#' * `slice_sample()` randomly selects ranges.
#' * `slice_min()` / `slice_max()` select ranges with the smallest or largest
#'   values of a metadata column.
#'
#' All functions preserve grouping: when `.data` has been grouped with
#' [group_by()], selection is performed within each group.
#'
#' @param .data a `Ranges` object.
#' @param ... <[`data-masking`][rlang::args_data_masking]> Integer row values
#'   indicating positions to keep.  Only used by `slice()`; ignored elsewhere.
#' @param n Number of ranges to select.  Mutually exclusive with `prop`.
#'   For `slice_min()` and `slice_max()`, negative values are not supported.
#' @param prop Fraction of ranges to select, in `(0, 1]`.  Mutually exclusive
#'   with `n`.
#' @param order_by <[`data-masking`][rlang::args_data_masking]> Unquoted name
#'   of a numeric metadata column to order by.  Used by `slice_min()` and
#'   `slice_max()`.
#' @param with_ties If `TRUE` (the default), all ranges tied at the boundary
#'   rank are kept, which may return more than `n` ranges.  Set to `FALSE` to
#'   return exactly `n`.  Used by `slice_min()` and `slice_max()`.
#' @param weight_by <[`data-masking`][rlang::args_data_masking]> Unquoted name
#'   of a non-negative numeric metadata column used as sampling weights.  Used
#'   by `slice_sample()`.
#' @param replace Should sampling be with replacement?  Default `FALSE`.  Used
#'   by `slice_sample()`.
#' @param .preserve Ignored; retained for compatibility with the dplyr generic.
#'
#' @return A `GRanges` (or `IRanges`) object of the same class as `.data`, with
#'   grouping structure re-applied when `.data` was grouped.
#' 
#' @method slice Ranges
#' @importFrom dplyr slice
#' @rdname slice-ranges
#'
#' @examples
#' df <- data.frame(start = 1:10,
#'                  width = 5,
#'                  seqnames = "seq1",
#'                  strand = sample(c("+", "-", "*"), 10, replace = TRUE),
#'                  gc = runif(10))
#' rng <- as_granges(df)
#' dplyr::slice(rng, 1:2)
#' dplyr::slice(rng, -n())
#' dplyr::slice(rng, -5:-n())
#' 
#' by_strand <- group_by(rng, strand)
#' 
#' # slice with group by finds positions within each group
#' dplyr::slice(by_strand, n())
#' dplyr::slice(by_strand, which.max(gc))
#' 
#' # if the index is beyond the number of groups slice are ignored
#' dplyr::slice(by_strand, 1:3)
#' 
#' 
#' @export
slice.Ranges <- function(.data, ..., .preserve = FALSE) {
  dots <- set_dots_unnamed(...)
  inx <- generate_slice(.data, dots)
  inx <- Reduce(union, inx)
  .data[inx, ]
}

#' @rdname slice-ranges
#' @method slice GroupedGenomicRanges
#' @export
slice.GroupedGenomicRanges <- function(.data, ..., .preserve = FALSE) {
  dots <- set_dots_unnamed(...)
  p <- group_partition(.data)
  len <- IRanges::width(p$part)
  rng <- .data@delegate
  inx <- IRanges::relist(p$ord, p$part)
  first <- NULL
  if (length(len) > 0L && slice_dots_invariant(dots, rng)) {
    # The dots give the same positions in every group: evaluate them once,
    # on the first group.  A warning sends them to the loop over groups,
    # which gives it again; the dots are pure, so a second run is safe.
    first <- tryCatch(list(unlist(generate_slice(rng[inx[[1L]]], dots))),
                      warning = function(w) NULL)
  }
  if (!is.null(first)) {
    first <- as.integer(first[[1L]])
    return(regroup_rows(.data, slice_rows_by_position(
      p, rep.int(first, length(len)),
      rep(seq_along(len), each = length(first))
    )))
  }
  pos <- lapply(inx, function(i) unlist(generate_slice(rng[i], dots)))
  pos <- as(pos, "IntegerList")
  regroup_rows(.data, slice_rows_by_position(
    p, unlist(pos, use.names = FALSE), rep(seq_along(len), lengths(pos))
  ))
}

# Base functions that compute nothing from where they are called.  A slice
# expression built only from these, constants and names that the data mask
# does not bind gives the same positions in every group.  Each entry
# promises that, also under S4 dispatch, so keep the list small.
slice_pure_funs <- list(base::`:`, base::`(`, base::c, base::`-`, base::`+`,
                        base::`*`, base::`[`, base::`[[`, base::seq_len,
                        base::seq.int, base::rep, base::rep_len,
                        base::length, base::max, base::min,
                        base::as.integer, base::as.numeric, base::as.double,
                        base::integer, base::numeric)

# Can the slice dots be evaluated once for all groups?  TRUE only when no
# expression uses a name the data mask binds (a column, a pronoun, n()) and
# every function it calls is, by identity, one of slice_pure_funs.
slice_dots_invariant <- function(dots, rng) {
  names <- mask_names(rng)
  for (q in dots) {
    refs <- quo_refs(q, names)
    if (length(refs$vars) > 0L || !refs_only(refs, slice_pure_funs)) {
      return(FALSE)
    }
  }
  TRUE
}

# Global row numbers, sorted, when group g[j] takes position m[j] within
# the partition `p` (group_partition()), as subsetting each group's rows by
# its positions and dropping the NAs gives: positions past the end of a group
# and NA positions take nothing, and a group with a negative position keeps
# its other rows.  The rows come from the groups' offsets in p$ord, so the
# work grows with the positions, except that a negative position marks the
# rows of the groups it drops from.  A group mixing a negative position with
# a positive or NA one goes to List subsetting, which gives its error.
slice_rows_by_position <- function(p, m, g) {
  len <- width(p$part)
  st <- start(p$part)
  neg <- !is.na(m) & m < 0L
  drops <- logical(length(len))
  drops[g[neg]] <- TRUE
  if (any(drops[g] & (is.na(m) | m > 0L))) {
    widths <- tabulate(g, length(len))
    mch <- IRanges::relist(m, IRanges::PartitioningByWidth(widths))
    inx <- IRanges::relist(p$ord, p$part)[mch]
    return(sort(unlist(inx[!is.na(inx)])))
  }
  keep <- !drops[g] & !is.na(m) & m >= 1L & m <= len[g]
  rows <- p$ord[st[g[keep]] + m[keep] - 1L]
  if (any(drops)) {
    kept <- rep.int(drops, len)
    d <- neg & -m <= len[g]
    kept[st[g[d]] - m[d] - 1L] <- FALSE
    rows <- c(rows, p$ord[kept])
  }
  sort(rows)
}

#' @rdname slice-ranges
#' @method slice GroupedIntegerRanges
#' @export
slice.GroupedIntegerRanges <- slice.GroupedGenomicRanges

#' @importFrom dplyr sample_n
sample_n.Ranges <- function(tbl, size, replace = FALSE, weight = NULL, ...) 
{
  size <- rlang::enquo(size)
  weight <- rlang::enquo(weight)
  slice(tbl, sample.int(n(), check_length(!!size, n(), replace = replace), 
                        replace = replace, prob = !!weight))
}

check_length <- function(length, n, replace = FALSE) {
  if (length <= n || replace) {
    return(invisible(length))
  }
  
  stop(
  paste("`size`` must be less than or equal to", n, 
        "the length of the data. Set `replace` = TRUE to use sampling with replacement")
  )
}

# the following generated by Claude Sonnet 4.6 as part of adding new slice functionality
# 2026-03-18

# ── slice_head() methods ───────────────────────────────────────────────────────

#' @rdname slice-ranges
#' @importFrom dplyr slice_head
#' @method slice_head Ranges
#' @export
slice_head.Ranges <- function(.data, ..., n = NULL, prop = NULL,
                              .preserve = FALSE) {
  inx <- head_tail_index(length(.data), n = n, prop = prop, from_head = TRUE)
  .data[inx, ]
}

#' @rdname slice-ranges
#' @method slice_head GroupedGenomicRanges
#' @export
slice_head.GroupedGenomicRanges <- function(.data, ..., n = NULL, prop = NULL,
                                            .preserve = FALSE) {
  apply_grouped_slice(
    .data,
    function(grp_size) head_tail_index(grp_size, n = n, prop = prop,
                                       from_head = TRUE)
  )
}

#' @rdname slice-ranges
#' @method slice_head GroupedIntegerRanges
#' @export
slice_head.GroupedIntegerRanges <- slice_head.GroupedGenomicRanges


# ── slice_tail() methods ───────────────────────────────────────────────────────

#' @rdname slice-ranges
#' @importFrom dplyr slice_tail
#' @method slice_tail Ranges
#' @export
slice_tail.Ranges <- function(.data, ..., n = NULL, prop = NULL,
                              .preserve = FALSE) {
  inx <- head_tail_index(length(.data), n = n, prop = prop, from_head = FALSE)
  .data[inx, ]
}

#' @rdname slice-ranges
#' @method slice_tail GroupedGenomicRanges
#' @export
slice_tail.GroupedGenomicRanges <- function(.data, ..., n = NULL, prop = NULL,
                                            .preserve = FALSE) {
  apply_grouped_slice(
    .data,
    function(grp_size) head_tail_index(grp_size, n = n, prop = prop,
                                       from_head = FALSE)
  )
}

#' @rdname slice-ranges
#' @method slice_tail GroupedIntegerRanges
#' @export
slice_tail.GroupedIntegerRanges <- slice_tail.GroupedGenomicRanges


# ── slice_sample() methods ─────────────────────────────────────────────────────

#' @rdname slice-ranges
#' @importFrom dplyr slice_sample
#' @method slice_sample Ranges
#' @export
slice_sample.Ranges <- function(.data, ..., n = NULL, prop = NULL,
                                weight_by = NULL, replace = FALSE,
                                .preserve = FALSE) {
  total   <- length(.data)
  size    <- resolve_n_prop(total, n = n, prop = prop, replace = replace)
  weights <- eval_weight_by(.data, rlang::enquo(weight_by))
  inx     <- sample.int(total, size, replace = replace, prob = weights)
  .data[inx, ]
}

#' @rdname slice-ranges
#' @method slice_sample GroupedGenomicRanges
#' @export
slice_sample.GroupedGenomicRanges <- function(.data, ..., n = NULL,
                                              prop = NULL, weight_by = NULL,
                                              replace = FALSE,
                                              .preserve = FALSE) {
  weight_quo <- rlang::enquo(weight_by)
  rng        <- .data@delegate
  grp_rows   <- .group_rows(.data)

  selected <- lapply(grp_rows, function(i) {
    sub       <- rng[i]
    size      <- resolve_n_prop(length(i), n = n, prop = prop, replace = replace)
    w         <- eval_weight_by(sub, weight_quo)
    local_inx <- sample.int(length(i), size, replace = replace, prob = w)
    i[local_inx]
  })

  regroup_rows(.data, sort(unlist(selected)))
}

#' @rdname slice-ranges
#' @method slice_sample GroupedIntegerRanges
#' @export
slice_sample.GroupedIntegerRanges <- slice_sample.GroupedGenomicRanges


# ── slice_min() methods ────────────────────────────────────────────────────────

#' @rdname slice-ranges
#' @importFrom dplyr slice_min
#' @method slice_min Ranges
#' @export
slice_min.Ranges <- function(.data, order_by, ..., n = NULL, prop = NULL,
                             with_ties = TRUE, .preserve = FALSE) {
  order_quo <- rlang::enquo(order_by)
  inx <- minmax_index(.data, order_quo, n = n, prop = prop,
                      with_ties = with_ties, decreasing = FALSE)
  .data[inx, ]
}

#' @rdname slice-ranges
#' @method slice_min GroupedGenomicRanges
#' @export
slice_min.GroupedGenomicRanges <- function(.data, order_by, ..., n = NULL,
                                           prop = NULL, with_ties = TRUE,
                                           .preserve = FALSE) {
  order_quo <- rlang::enquo(order_by)
  apply_grouped_minmax(.data, order_quo, n = n, prop = prop,
                       with_ties = with_ties, decreasing = FALSE)
}

#' @rdname slice-ranges
#' @method slice_min GroupedIntegerRanges
#' @export
slice_min.GroupedIntegerRanges <- slice_min.GroupedGenomicRanges


# ── slice_max() methods ────────────────────────────────────────────────────────

#' @rdname slice-ranges
#' @importFrom dplyr slice_max
#' @method slice_max Ranges
#' @export
slice_max.Ranges <- function(.data, order_by, ..., n = NULL, prop = NULL,
                             with_ties = TRUE, .preserve = FALSE) {
  order_quo <- rlang::enquo(order_by)
  inx <- minmax_index(.data, order_quo, n = n, prop = prop,
                      with_ties = with_ties, decreasing = TRUE)
  .data[inx, ]
}

#' @rdname slice-ranges
#' @method slice_max GroupedGenomicRanges
#' @export
slice_max.GroupedGenomicRanges <- function(.data, order_by, ..., n = NULL,
                                           prop = NULL, with_ties = TRUE,
                                           .preserve = FALSE) {
  order_quo <- rlang::enquo(order_by)
  apply_grouped_minmax(.data, order_quo, n = n, prop = prop,
                       with_ties = with_ties, decreasing = TRUE)
}

#' @rdname slice-ranges
#' @method slice_max GroupedIntegerRanges
#' @export
slice_max.GroupedIntegerRanges <- slice_max.GroupedGenomicRanges


# ── Internal helpers ───────────────────────────────────────────────────────────

# Resolve n / prop to a concrete integer size.  As in dplyr, an n larger
# than `total` is cut to `total`, except when sampling with replacement.
resolve_n_prop <- function(total, n = NULL, prop = NULL, replace = FALSE) {
  if (!is.null(n) && !is.null(prop)) {
    stop("Exactly one of `n` or `prop` must be supplied, not both.")
  }
  if (!is.null(prop)) {
    if (prop <= 0 || prop > 1) stop("`prop` must be in (0, 1].")
    n <- max(1L, floor(prop * total))
  }
  if (is.null(n)) n <- 1L  # default to n = 1
  n <- as.integer(n)
  if (!replace) n <- min(n, as.integer(total))
  n
}

# Build a positional index for head / tail selection.
head_tail_index <- function(total, n = NULL, prop = NULL, from_head) {
  size <- resolve_n_prop(total, n = n, prop = prop)
  if (from_head) seq_len(size) else seq.int(total - size + 1L, total)
}

# Evaluate an optional weight_by quosure against .data (core and metadata columns).
eval_weight_by <- function(.data, weight_quo) {
  if (rlang::quo_is_null(weight_quo)) return(NULL)
  os <- overscope_ranges(.data)
  w <- rlang::eval_tidy(weight_quo, data = os)
  if (methods::is(w, "Rle")) w <- as.vector(w)
  if (!is.numeric(w)) stop("`weight_by` must evaluate to a numeric vector.")
  if (length(w) != length(.data)) {
    stop("`weight_by` must be the same length as `.data`.")
  }
  if (any(w < 0, na.rm = TRUE)) stop("`weight_by` values must be non-negative.")
  w
}

# Shared guard used by slice_min / slice_max.
check_column_numeric <- function(x, col) {
  if (!is.numeric(x)) {
    stop(paste0("`", col, "` must be a numeric column for slice_min / slice_max"))
  }
}

# Build an ordering index for slice_min / slice_max.
minmax_index <- function(.data, order_quo, n = NULL, prop = NULL, with_ties,
                         decreasing) {
  os   <- overscope_ranges(.data)
  vals <- rlang::eval_tidy(order_quo, data = os)
  if (methods::is(vals, "Rle")) vals <- as.vector(vals)
  check_column_numeric(vals, rlang::as_label(order_quo))
  if (length(vals) != length(.data)) {
    stop("`order_by` must be the same length as `.data`.")
  }

  total <- length(.data)
  size  <- resolve_n_prop(total, n = n, prop = prop)
  ord   <- order(vals, decreasing = decreasing, na.last = NA)

  if (with_ties) {
    threshold <- vals[ord[min(size, length(ord))]]
    keep <- if (decreasing) which(vals >= threshold) else which(vals <= threshold)
    sort(keep)
  } else {
    sort(ord[seq_len(min(size, length(ord)))])
  }
}

# Apply a grouped slice using a per-group index function.
# `index_fn` receives the group size and returns *local* indices.  It
# depends on the size alone, so it runs once per distinct size.  The sizes
# run in group order, so the first error is the first group's error.
apply_grouped_slice <- function(.data, index_fn) {
  p <- group_partition(.data)
  len <- IRanges::width(p$part)
  sizes <- unique(len)
  pos <- lapply(sizes, function(s) {
    i <- index_fn(s)
    i[i >= 1L & i <= s]
  })
  pos <- pos[match(len, sizes)]
  regroup_rows(.data, slice_rows_by_position(
    p, as.integer(unlist(pos, use.names = FALSE)),
    rep(seq_along(len), lengths(pos))
  ))
}

# Base functions that act element by element.  An order_by built from
# these, constants and columns has the same values in a group as on the
# whole Ranges, so slice_min() and slice_max() can evaluate it once.
minmax_rowwise_funs <- list(base::`+`, base::`-`, base::`*`, base::`/`,
                            base::`^`, base::`(`, base::abs)

# Grouped min / max helper.
apply_grouped_minmax <- function(.data, order_quo, n = NULL, prop = NULL,
                                 with_ties, decreasing) {
  rng <- .data@delegate
  vals <- minmax_rowwise_values(rng, order_quo)
  if (is.null(vals)) {
    selected <- lapply(.group_rows(.data), function(i) {
      local_inx <- minmax_index(rng[i], order_quo, n = n, prop = prop,
                                with_ties = with_ties, decreasing = decreasing)
      i[local_inx]
    })
    return(regroup_rows(.data, sort(unlist(selected))))
  }

  # rows group by group; within a group, by value, NAs dropped, as
  # minmax_index() orders each group
  p <- group_partition(.data)
  len <- IRanges::width(p$part)
  vals <- vals[p$ord]
  gid <- rep(seq_along(len), len)
  o <- order(gid, vals, decreasing = c(FALSE, decreasing),
             method = "radix", na.last = NA)
  g <- gid[o]
  sizes <- unique(len)
  size <- vapply(sizes, function(s) resolve_n_prop(s, n = n, prop = prop),
                 integer(1))[match(len, sizes)]
  # the number of rows each group keeps before ties, and the rank of each
  # ordered row within its group
  take <- pmin(size, tabulate(g, length(len)))
  rank <- sequence(tabulate(g, length(len)))
  if (with_ties) {
    # a group's threshold is the value at its last taken rank
    last <- o[rank == take[g]]
    threshold <- rep(NA_real_, length(len))
    threshold[gid[last]] <- vals[last]
    t <- threshold[gid]
    keep <- if (decreasing) vals >= t else vals <= t
    rows <- p$ord[which(keep)]
  } else {
    rows <- p$ord[o[rank <= take[g]]]
  }
  regroup_rows(.data, sort(rows))
}

# The order_by values on the whole Ranges, when they equal the values that
# each group gives on its own: order_by uses only columns, constants and
# minmax_rowwise_funs, and gives a numeric value per range.  Otherwise
# NULL, and each group evaluates order_by itself.
minmax_rowwise_values <- function(rng, order_quo) {
  names <- mask_names(rng)
  refs <- quo_refs(order_quo, names)
  if (any(refs$vars %in% mask_pronouns) ||
      !refs_only(refs, minmax_rowwise_funs) ||
      !leaves_scalar(rlang::quo_get_expr(order_quo), names,
                     rlang::quo_get_env(order_quo))) {
    return(NULL)
  }
  vals <- rlang::eval_tidy(order_quo, data = overscope_ranges(rng))
  if (methods::is(vals, "Rle")) vals <- as.vector(vals)
  if (!is.numeric(vals) || length(vals) != length(rng)) return(NULL)
  vals
}

# Is every argument leaf of `expr` that the mask does not bind (`names`)
# a value of length 1?  A leaf is a constant, or a name looked up in `env`.
# A longer vector recycles across a group differently than across the whole
# Ranges, so each group must evaluate it, and give its own error.
leaves_scalar <- function(expr, names, env) {
  if (is.symbol(expr)) {
    nm <- as.character(expr)
    if (nm %in% names) return(TRUE)
    val <- get0(nm, envir = env, inherits = TRUE)
    return(length(val) == 1L)
  }
  if (is.call(expr)) {
    for (arg in as.list(expr)[-1L]) {
      if (!leaves_scalar(arg, names, env)) return(FALSE)
    }
    return(TRUE)
  }
  length(expr) == 1L
}
