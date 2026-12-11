# ported from HelloRanges
# Returns `n` missing values of the same type as `x`. The missing value is:
# - an empty range for IRanges and GRanges columns,
# - an empty element for list-like S4 columns (CharacterList, DNAStringSet,
#   GRangesList, SplitDataFrameList, ...), because they cannot be subset by NA,
# - a row of missing values for nested DataFrame and data.frame columns,
# - NA for all other columns.
# With `n = 0`, it returns a zero-length `x` that keeps attributes such as
# factor levels.
na_cols <- function(x, n = 1L) {
  n <- as.integer(n)
  if (n == 0L)
    return(S4Vectors::extractROWS(x, integer(0)))
  if (is(x, "IntegerRanges"))
    return(rep(IRanges(0L, -1L), n))
  if (is(x, "GenomicRanges"))
    return(rep(GRanges(".", IRanges(0L, -1L)), n))
  # DataFrame extends List, so it must come before the List branch
  if (is(x, "DataFrame"))
    return(na_dframe(x, n))
  if (is.data.frame(x)) {
    ans <- x[rep(NA_integer_, n), , drop = FALSE]
    rownames(ans) <- NULL
    return(ans)
  }
  if (is(x, "Rle"))
    return(S4Vectors::Rle(na_cols(S4Vectors::decode(x), n)))
  if (is(x, "List") || is(x, "XStringSet")) {
    # extractROWS() takes zero rows also when the flesh is a DataFrame,
    # where `[0L]` would take zero columns
    flesh <- S4Vectors::extractROWS(
      BiocGenerics::unlist(x, use.names = FALSE),
      integer(0)
    )
    return(BiocGenerics::relist(flesh, IRanges::PartitioningByEnd(integer(n))))
  }
  S4Vectors::extractROWS(x, rep(NA_integer_, n))
}

na_dframe <- function(dframe, nrows) {
  # IRanges special case for mcols is null
  if (is.null(ncol(dframe))) return(NULL)

  empty <- new("DFrame", nrows = as.integer(nrows))
  for (i in colnames(dframe)) {
    col <- dframe[[i]]
    empty[[i]] <- tryCatch(
      na_cols(col, nrows),
      error = function(e) {
        stop(
          "Cannot fill metadata column '", i, "' of class '", class(col)[1],
          "' with missing values for ranges without an overlap: ",
          conditionMessage(e),
          call. = FALSE
        )
      }
    )
  }
  empty
}

# distance() for IntegerRanges takes no extra arguments, and the
# GenomicRanges method needs only ignore.strand from the overlap arguments.
overlap_distance <- function(left, right, ignore.strand = FALSE, ...) {
  if (is(left, "GenomicRanges")) {
    return(GenomicRanges::distance(left, right, ignore.strand = ignore.strand))
  }
  IRanges::distance(left, right)
}

.join_overlap_left <- function(x, y, suffix, f_in, distance = FALSE, ...) {
  # generate hits
  hits <- make_hits(x, y, f_in, ...)
  # overlaps found
  left <- x[queryHits(hits), ]
  right <- y[subjectHits(hits), ]
  mcols(left) <- mcols_overlaps_update(left, right, suffix)

  # add distance if requested
  if (distance) {
    if ("distance" %in% names(mcols(left))) {
      stop(
        "`distance = TRUE` adds a metadata column named 'distance', ",
        "but the joined ranges already have one. ",
        "Rename that column before the join.",
        call. = FALSE
      )
    }
    mcols(left)$distance <- overlap_distance(left, right, ...)
  }

  # overlaps not found
  only_left <- rep(TRUE, queryLength(hits))
  only_left[queryHits(hits)] <- FALSE

  # ranges object
  rng_only_left <- x[only_left]

  # if there are no right mcols create an empty DataFrame
  # otherwise propagate missing values to the outer frame
  mcols_outer <- na_dframe(mcols(right), sum(only_left))
  
  if (!is.null(mcols(rng_only_left))) {
    mcols(rng_only_left) <- cbind(mcols(rng_only_left), mcols_outer)

  } else {
    mcols(rng_only_left) <- mcols_outer
  }

  # take the suffixed names of `left` before the distance column is added,
  # because both x and y can have unsuffixed columns of the same name here
  outer_names <- names(mcols(left))
  if (distance) {
    outer_names <- outer_names[-length(outer_names)]
  }
  if (NCOL(mcols(rng_only_left)) != length(outer_names)) {
    stop("internal error: the metadata columns of ranges with and ",
         "without an overlap do not match", call. = FALSE)
  }
  if (length(outer_names) > 0) {
    names(mcols(rng_only_left)) <- outer_names
  }

  # add NA distances last, so the columns line up with those of `left`
  if (distance) {
    if (is.null(mcols(rng_only_left))) {
      mcols(rng_only_left) <- S4Vectors::make_zero_col_DFrame(length(rng_only_left))
    }
    mcols(rng_only_left)$distance <- rep(NA_integer_, length(rng_only_left))
  }

  left_outer <- c(left, rng_only_left)
  left_outer <- left_outer[order(c(queryHits(hits), which(only_left)))]
  left_outer
}

#' @importFrom S4Vectors queryLength decode
#' @importFrom Seqinfo seqlevels seqlevels<-
#' @rdname overlap-joins
#' @export
join_overlap_left <- function(x, y, maxgap, minoverlap, suffix = c(".x", ".y"), distance) {
  UseMethod("join_overlap_left")
}

#' @export
join_overlap_left.IntegerRanges <- function(x,y, maxgap = -1L, minoverlap = 0L, 
  suffix = c(".x", ".y"), distance = FALSE) {
  .join_overlap_left(x,y, suffix, findOverlaps, 
                 maxgap = maxgap, 
                 minoverlap = minoverlap, 
                 type = "any",
                 select = "all",
                 distance = distance)
}

#' @export
join_overlap_left.GenomicRanges <- function(x, y, maxgap = -1L, minoverlap = 0L,
                                            suffix = c(".x", ".y"), distance = FALSE) {
  .join_overlap_left(x,
                     y, 
                     suffix, 
                     findOverlaps, 
                     maxgap = maxgap, 
                     minoverlap = minoverlap, 
                     type = "any",
                     select = "all",
                     ignore.strand = TRUE,
                     distance = distance)
}

#' @rdname overlap-joins
#' @export
join_overlap_left_within <- function(x, y, maxgap, minoverlap, suffix = c(".x", ".y")) {
  UseMethod("join_overlap_left_within")
}

#' @export
join_overlap_left_within.IntegerRanges <- function(x, y, maxgap = -1L, minoverlap = 0L, suffix = c(".x", ".y")) {
  .join_overlap_left(x,y, suffix, findOverlaps, 
                     maxgap = maxgap, 
                     minoverlap = minoverlap, 
                     type = "within",
                     select = "all")
}

#' @export
join_overlap_left_within.GenomicRanges <- function(x, y, maxgap = -1L, minoverlap = 0L, suffix = c(".x", ".y")) {
  .join_overlap_left((x),
                     (y), 
                     suffix, 
                     findOverlaps, 
                     maxgap = maxgap, 
                     minoverlap = minoverlap, 
                     type = "within",
                     select = "all",
                     ignore.strand = TRUE)
}

#' @rdname overlap-joins
#' @export
join_overlap_left_directed <- function(x, y, maxgap, minoverlap, suffix = c(".x", ".y"), distance) {
  UseMethod("join_overlap_left_directed")
}


#' @export
join_overlap_left_directed.GenomicRanges <- function(x, y, maxgap = -1L, minoverlap = 0L,
                                                     suffix = c(".x", ".y"), distance = FALSE) {
  .join_overlap_left((x),
                     (y), 
                     suffix, 
                     findOverlaps, 
                     maxgap = maxgap, 
                     minoverlap = minoverlap, 
                     type = "any",
                     select = "all",
                     ignore.strand = FALSE,
                     distance = distance)
}

#' @rdname overlap-joins
#' @export
join_overlap_left_within_directed <- function(x, y, maxgap, minoverlap, suffix = c(".x", ".y")) {
  UseMethod("join_overlap_left_within_directed")
}


#' @export
join_overlap_left_within_directed.GenomicRanges <- function(x, y, maxgap = -1L, minoverlap = 0L, suffix = c(".x", ".y")) {
  .join_overlap_left(x,
                     y, 
                     suffix, 
                     findOverlaps, 
                     maxgap = maxgap, 
                     minoverlap = minoverlap, 
                     type = "within",
                     select = "all",
                     ignore.strand = FALSE)
}
