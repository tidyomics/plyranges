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

