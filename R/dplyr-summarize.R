summarize_rng <- function(.data, dots) {
  overscope <- overscope_ranges(.data)
  ans <- overscope_eval_update(overscope, dots, FALSE)
  
  # maintain list columns instead of collapsing them
  is_list <- vapply(ans, function(.) is(., "List") || is(., "list"), logical(1))
  
  # compress list columns
  if (any(is_list)) {
    nr <- check_n(.data)
    for (i in which(is_list)) {
      if (length(ans[[i]]) == 1) {
        ans[[i]] <- as(rep(ans[[i]], nr), "CompressedList")
      } else {
        
        if (all(lengths(ans[[i]]) == length(ans[[i]][[1]]))) {
          ans[[i]] <- as(BiocGenerics::Reduce(S4Vectors::pc, ans[[i]]), 
                         "CompressedList")
          # check length is equal to number of rows or records
          stopifnot(length(ans[[i]]) == nr)
        }
        

      }
    } 
  }
  
  results <- DataFrame(ans)
  rownames(results) <- NULL
  results
}

check_n <- function(.data) {
  if (is(.data, "GroupedGenomicRanges") || is(.data, "GroupedIntegerRanges")) {
    return(.data@n)
  }
  1L
}

#' Reduce multiple values in a Ranges down to a single value
#'
#' @param .data a Ranges object
#' @param ... Name-value pairs of summary functions. The name will be the 
#' name of the variable in the result. The value should be an expression that 
#' will return a value that has length one or length equal to the number of 
#' groups.
#' 
#' @details Creates one or more variables as a \code{S4Vectors::\link[S4Vectors:DataFrame-class]{DataFrame()}}
#' from the input Ranges object. If the ranges object is grouped, there will
#' be a row for each group. Because grouping may remove whether a Ranges object
#' is valid, a DataFrame is always returned.
#'
#' @return A \code{S4Vectors::\link[S4Vectors:DataFrame-class]{DataFrame()}}
#' @importFrom S4Vectors rbind cbind
#' @importFrom dplyr summarise summarize
#' @examples
#' df <- data.frame(start = 1:10, width = 5,  seqnames = "seq1",
#' strand = sample(c("+", "-", "*"), 10, replace = TRUE), gc = runif(10))
#' rng <- as_granges(df)
#' rng %>% summarise(gc = mean(gc))
#' rng %>% group_by(strand) %>% summarise(gc = mean(gc))
#' @method summarise Ranges
#' @rdname ranges-summarise
#' @export
summarise.Ranges <- function(.data, ...) {
  dots <- set_dots_named(...)
  summarize_rng(.data, dots)
}

#' @method summarise DelegatingGenomicRanges
#' @export
summarise.DelegatingGenomicRanges <- function(.data, ...) {
  dots <- set_dots_named(...)
  delegate <- .data@delegate
  summarize_rng(delegate, dots)
}

#' @method summarise DelegatingGenomicRanges
#' @export
summarise.DelegatingIntegerRanges <- function(.data, ...) {
  dots <- set_dots_named(...)
  delegate <- .data@delegate
  summarize_rng(delegate, dots)
}

#' @importFrom rlang !!! enquos
#' @importFrom dplyr bind_cols bind_rows
#' @method summarise GroupedGenomicRanges
#' @export
summarise.GroupedGenomicRanges <- function(.data, ...) {
  dots <- set_dots_named(...)
  md <- .data@group_keys
  res <- cbind(md, summarize_rng(.data, dots))
  gvars <- group_vars(.data)
  o <- key_order(res[, gvars, drop = FALSE])
  if (is.null(o)) o <- order(res[, gvars])
  res[o, ]
}

# The order of the rows of `keys`, a DataFrame of grouping columns, that
# order() gives, found with a radix sort.  A radix sort orders strings by
# their bytes and order() by the locale's collation, so the radix order is
# kept only when each row's keys are strictly greater, under `<` (which
# collates as order() does), than the keys of the row before it: then it is
# the only sorted order.  NULL when that check fails or a column is not a
# plain character, numeric or logical vector, a factor or an Rle of one, so
# the caller sorts with order().
key_order <- function(keys) {
  cols <- lapply(as.list(keys), function(col) {
    if (is(col, "Rle")) col <- S4Vectors::decode(col)
    if (is.factor(col)) col <- as.integer(col)
    if ((is.character(col) || is.numeric(col) || is.logical(col)) &&
        !is.object(col)) col
  })
  if (any(vapply(cols, is.null, logical(1)))) return(NULL)
  o <- do.call(order, c(unname(cols), method = "radix"))
  pairs <- seq_len(max(length(o) - 1L, 0L))
  for (col in cols) {
    a <- col[o[pairs]]
    b <- col[o[pairs + 1L]]
    lt <- a < b
    if (anyNA(lt) || any(!lt & a > b)) return(NULL)
    pairs <- pairs[!lt]
    if (length(pairs) == 0L) return(o)
  }
  NULL
}

#' @method summarise GroupedIntegerRanges
#' @export
summarise.GroupedIntegerRanges <- summarise.GroupedGenomicRanges