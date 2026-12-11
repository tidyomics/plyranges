# test-groups.R
context("Grouped Ranges and grouping")

gr0  <- GRanges()
ir0 <- IRanges()
gr1 <- GRanges(seqnames = "seq1",
               strand = c(rep("+", 4), rep("-", 3), rep("*", 3)),
               ranges = IRanges(start = 1:10, width = 5),
               score = as.integer(c(0,3,4,5,10,14,0, 0, 4,8)))

test_that("grouping works on empty ranges", {
  expect_s4_class(gr0 %>% group_by(seqnames), "GroupedGenomicRanges")
  expect_s4_class(ir0 %>% group_by(start), "GroupedIntegerRanges")
})

test_that("throws invalid object if group not found", {
  expect_error(gr0 %>% group_by(st))
  expect_error(ir0 %>% group_by(st))
})

test_that("grouping doesn't allow character names", {
  expect_error(gr0 %>% group_by("seqnames"))
  expect_error(ir0 %>% group_by("start"))
})

test_that("group_vars works as expected", {
  gr_by_strand_score <- gr1 %>% group_by(strand, score)
  expect_equal(group_vars(gr_by_strand_score),
                   c("strand", "score"))
  ir_by_start <- ir0 %>% group_by(start)
  expect_equal(group_vars(ir_by_start), "start")
})

test_that("ungrouping works as expected", {
  gr_by_strand_score <- gr1 %>% group_by(strand, score)
  gr_by_score <- gr1 %>% group_by(score)
  expect_identical(ungroup(gr_by_strand_score), gr1)
  expect_equivalent(gr_by_strand_score %>% ungroup(strand), gr_by_score)
})

test_that("grouping after filter or mutate leaves groups in tact", {
            by_strand <- gr1 %>% group_by(strand) %>% mutate(new_score = mean(score))
            expect_s4_class(by_strand, "GroupedGenomicRanges")
            expect_equal("strand", group_vars(by_strand))
            by_strand_filter <- gr1 %>% group_by(score) %>% filter(n() >= 2)
            expect_s4_class(by_strand_filter, "GroupedGenomicRanges")
            expect_equal("score", group_vars(by_strand_filter))
})

test_that("group by matches HelloRanges", {
  oldwd <- getwd()
  setwd(system.file("unitTests", "data", "groupby", package="HelloRanges"))

  a <- read_bed("values3.header.bed")
  exp <- GRanges(seqnames = c(rep("chr1", 5), rep("chr3",4)),
                 ranges = IRanges(start = c(1, 11, 12, 21, 121,1,11,21,121),
                                  end = c(10, 20, 21, 30, 130, 10, 20, 30, 130)),
                 strand = "*",
                 score.sum = c(10,5,5,45,1,1,2,3,8))

  result <- a %>%
    group_by(seqnames, start, end) %>%
    summarise(score.sum = sum(score)) %>%
    as_granges() %>%
    sort()

  expect_identical(exp, result)
  setwd(oldwd)
})

test_that("ungroup/groups/group_vars on ordinary Ranges",{
  expect_identical(ungroup(gr1), gr1)
  expect_identical(ungroup(ranges(gr1)), ranges(gr1))
  expect_null(groups(gr1))
  expect_null(groups(ranges(gr1)))
  expect_identical(group_vars(gr1), character(0))
  expect_identical(group_vars(ranges(gr1)), character(0))
})

# issue #42
test_that("group_by does not allow unknown columns", {
  gr <- GRanges("chr1", IRanges(start = 1:6, width = 10))
  foo <- 1:6
  expect_error(group_by(gr, foo), "Column `foo` is unknown")
  expect_error(group_by(gr, strand, foo), "Column `foo` is unknown")
})




# ---- regressions in the grouped fast paths --------------------------------

gr_g <- GRanges("chr1", IRanges(1:6, width = 1),
                x = c(1, 1, 2, 2, 3, 3), score = c(1, 2, 3, 4, 5, 6),
                a = letters[1:6])

# the new columns of a grouped mutate on `gr`, and the same mutate by dplyr
# on a data.frame copy, grouped by x
mutate_both <- function(gr, ...) {
  got <- mcols(mutate(group_by(gr, x), ...))
  df <- dplyr::group_by(as.data.frame(gr), x)
  want <- dplyr::ungroup(dplyr::mutate(df, ...))
  new <- setdiff(names(want), names(as.data.frame(gr)))
  list(got = as.list(got[new]), want = as.list(want[new]))
}

test_that("mutate of a grouping column updates the groups", {
  g2 <- mutate(group_by(gr_g, x), x = x %% 2)
  expect_equal(sort(group_keys(g2)$x), c(0, 1))
  expect_equal(mcols(mutate(g2, m = mean(score)))$m, rep(3.5, 6))

  g10 <- mutate(group_by(gr_g, x), x = x * 10)
  expect_equal(group_keys(filter(g10, score > 0))$x, c(10, 20, 30))
  expect_equal(group_keys(dplyr::slice(g10, 1))$x, c(10, 20, 30))
  expect_equal(as.data.frame(summarise(g10, n = n()))$x, c(10, 20, 30))

  # later expressions in the same call still use the old groups, as in dplyr
  m <- mutate(group_by(gr_g, x), x = 1, s = sum(score))
  expect_equal(mcols(m)$s, c(3, 3, 7, 7, 11, 11))
  expect_equal(nrow(group_keys(m)), 1L)

  # a core grouping column
  gs <- group_by(gr1, strand)
  expect_equal(nrow(as.data.frame(summarise(mutate(gs, strand = "+"), n = n()))), 1L)
})

test_that("NA and NaN keys form groups of their own, as in dplyr", {
  x <- c(1.5, NA, NaN, 0, NA, 1.5)
  gr_na <- GRanges("chr1", IRanges(1:6, width = 1), x = x, score = 1:6)
  g <- group_by(gr_na, x)
  expect_equal(as.integer(g@group_indices), c(1L, 2L, 3L, 4L, 2L, 1L))
  expect_equal(start(filter(g, TRUE)), 1:6)
  expect_equal(start(filter(g, score == max(score))), 3:6)
  expect_equal(start(dplyr::slice(g, n())), 3:6)

  df <- dplyr::group_by(data.frame(x = x, score = 1:6), x)
  got <- as.data.frame(summarise(g, n = n(), s = sum(score)))
  want <- as.data.frame(dplyr::summarise(df, n = dplyr::n(), s = sum(score)))
  # plyranges sorts keys with order(), which leaves NA before NaN here, and
  # dplyr puts NaN first: compare with NA, then NaN, last
  by_key <- function(d) {
    d <- d[order(is.nan(d$x), is.na(d$x), d$x), ]
    rownames(d) <- NULL
    d
  }
  expect_equal(by_key(got), by_key(want))
  expect_equal(mcols(mutate(g, m = mean(score)))$m,
               dplyr::mutate(df, m = mean(score))$m)

  # several key columns, one of them complex
  gc <- group_by(GRanges("chr1", IRanges(1:4, width = 1),
                         z = c(1i, NA, NA, 1i), k = c(NA, NA, 2, NA)), z, k)
  expect_equal(as.integer(gc@group_indices), c(1L, 2L, 3L, 1L))
})

test_that("rows with an NA group index are in no group", {
  # an S4 key column sends group_by() to the DataFrame match() fallback,
  # which gives NA and NaN doubles an NA group index
  gr_na <- GRanges("chr1", IRanges(1:6, width = 1),
                   x = c(1.5, NA, NaN, 0, NA, 1.5), score = 1:6)
  gr_na$r <- IRanges(rep(1L, 6), width = 1)
  g <- suppressWarnings(group_by(gr_na, r, x))
  expect_equal(as.integer(g@group_indices), c(1L, NA, NA, 4L, NA, 1L))
  # as.data.frame() of the IRanges column warns "'optional' argument was
  # ignored"
  expect_equal(start(suppressWarnings(filter(g, score > 0))), c(1L, 4L, 6L))
  expect_equal(start(suppressWarnings(dplyr::slice(g, 1))), c(1L, 4L))
  expect_equal(
    suppressMessages(mcols(mutate(g, m = mean(score)))$m),
    c(3.5, 4, 3.5)
  )
})

test_that("grouped mutate looks names up as dplyr's data mask does", {
  a <- "global"
  for (r in list(
    mutate_both(gr_g, l = get("a")),
    mutate_both(gr_g, l = paste(a, collapse = "")),
    mutate_both(gr_g, l = { z <- score; z * 2 }),
    mutate_both(gr_g, l = n(), k = cur_group_id()),
    mutate_both(gr_g, l = .data$score + nchar(.env$a)),
    mutate_both(gr_g, l = score - mean(score), k = l * 2),
    mutate_both(gr_g, l = dplyr::across(score, mean)$score)
  )) {
    expect_equal(r$got, r$want)
  }
  skip_if_not_installed("glue")
  r <- mutate_both(gr_g, l = as.character(glue::glue("{a}")))
  expect_equal(r$got, r$want)
  expect_equal(r$got$l, letters[1:6])
})

test_that("a warning in grouped mutate does not change the random draws", {
  set.seed(1)
  got <- suppressWarnings(mcols(mutate(group_by(gr_g, x), r = runif(1),
                                       z = as.integer(a))))$r
  after <- runif(1)
  set.seed(1)
  want <- dplyr::mutate(dplyr::group_by(as.data.frame(gr_g), x), r = runif(1))$r
  expect_equal(got, want)
  expect_equal(after, runif(1))
})

test_that("grouped mutate takes the closures only for pure expressions", {
  is_pure <- function(...) {
    dots <- plyranges:::set_dots_named(...)
    vapply(dots, plyranges:::mutate_quo_is_pure, logical(1),
           cols = c("score", "a", "gc"))
  }
  expect_true(all(is_pure(score - mean(score), gc / sum(gc),
                          paste(a, collapse = ""), median(score), 3, score)))
  # these look names up, draw random numbers or need dplyr's mask
  expect_false(any(is_pure(get("a"), runif(1), n(), .data$score,
                           dplyr::across(score, mean))))
  # a function of the same name is not base's.  (A local mean() would not
  # do: plyranges binds the Bioconductor mean() generic in front of it.)
  sum <- function(x) x
  expect_false(is_pure(sum(score)))
})

test_that("mutate of a grouping column to NULL errors, as in dplyr", {
  expect_error(mutate(group_by(gr_g, x), x = NULL), "missing")
})

test_that("a core column mutate regroups ranges grouped by another core column", {
  gr_e <- GRanges("chr1", IRanges(c(1, 5, 9), width = c(4, 4, 2)), k = 1:3)
  out <- mutate(group_by(gr_e, end), width = 10)
  expect_equal(group_keys(out)$end, c(10L, 14L, 18L))
  expect_equal(as.data.frame(summarise(out, n = n()))$end, c(10L, 14L, 18L))

  out <- mutate(group_by(gr_e, width), start = 1)
  expect_equal(group_keys(out)$width, sort(unique(width(out))))

  # a metadata grouping column keeps its groups
  out <- mutate(group_by(gr_e, k), width = 10)
  expect_equal(group_keys(out)$k, 1:3)
})

test_that("grouped mutate recycles an injected constant over all rows, as dplyr", {
  v <- 1:6
  r <- mutate_both(gr_g, y = !!v)
  expect_equal(r$got, r$want)
  expect_equal(r$got$y, v)
})

test_that("group_data() on ungrouped ranges gives one group of every row", {
  ir <- as_iranges(data.frame(start = 1:4, width = 2))
  gd <- dplyr::group_data(ir)
  expect_equal(nrow(gd), 1L)
  expect_equal(as.list(gd$.rows), list(1:4))
})

test_that("group_split() takes .keep, and keep with a warning (#104)", {
  gr <- as_granges(data.frame(seqnames = "chr1", start = 1:4, width = 2,
                              g = c("a", "a", "b", "b")))
  by_g <- group_by(gr, g)
  dropped <- group_split(by_g, .keep = FALSE)
  expect_length(dropped, 2L)
  expect_false("g" %in% names(mcols(dropped[[1]])))
  expect_true("g" %in% names(mcols(group_split(by_g)[[1]])))
  expect_warning(old <- group_split(by_g, keep = FALSE), "deprecated")
  expect_identical(old, dropped)
  # ungrouped ranges with grouping variables in ...
  expect_identical(group_split(gr, g, .keep = FALSE), dropped)
})
