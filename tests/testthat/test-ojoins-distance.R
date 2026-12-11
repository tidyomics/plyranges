# test-overlaps-distance.R
context("overlap joins with distance")

a <- GRanges(
  seqnames = "chr1",
  ranges = IRanges(c(11, 66, 101), c(15, 70, 110)),
  strand = c("+", "-", "+"),
  a_name = paste0("a", 1:3),
  a_score = 1:3
)

b <- GRanges(
  seqnames = "chr1",
  strand = c("-", "+", "-", "+"),
  ranges = IRanges(c(21, 31, 41, 51), c(30, 40, 50, 60)),
  b_name = paste0("b", 1:4),
  b_score = 3:6
)

test_that("left overlap joins respect maxgap", {
  target <- join_overlap_left(a, b, maxgap = 5)
  expect_identical(granges(target), granges(a))
  expect_identical(target$b_name, c("b1", "b4", NA))
  expect_identical(target$b_score, c(3L, 6L, NA))
  expect_null(target$distance)

  target <- join_overlap_left_directed(a, b, maxgap = 15)
  expect_identical(granges(target), granges(a))
  expect_identical(target$b_name, c("b2", "b3", NA))
})

test_that("nearest joins add distance", {
  target <- join_nearest(a, b, distance = TRUE)
  expect_identical(target$b_name, c("b1", "b4", "b4"))
  expect_identical(target$distance, c(5L, 5L, 40L))

  # a3 has nothing downstream, so it is dropped
  target <- join_nearest_downstream(a, b, distance = TRUE)
  expect_identical(target$a_name, c("a1", "a2"))
  expect_identical(target$b_name, c("b2", "b3"))
  expect_identical(target$distance, c(15L, 15L))
})

test_that("left overlap joins add distance and keep column types", {
  target <- join_overlap_left(a, b, maxgap = 15, distance = TRUE)
  expect_identical(target$a_name, c("a1", "a1", "a2", "a2", "a3"))
  expect_identical(target$b_name, c("b1", "b2", "b3", "b4", NA))
  expect_identical(target$b_score, c(3L, 4L, 5L, 6L, NA))
  expect_identical(target$distance, c(5L, 15L, 15L, 5L, NA))
  expect_identical(
    colnames(mcols(target)),
    c("a_name", "a_score", "b_name", "b_score", "distance")
  )

  target <- join_overlap_left_directed(a, b, maxgap = 15, distance = TRUE)
  expect_identical(target$b_name, c("b2", "b3", NA))
  expect_identical(target$b_score, c(4L, 5L, NA))
  expect_identical(target$distance, c(15L, 15L, NA))
})

test_that("left overlap joins stop if a 'distance' column exists", {
  # only one side has a distance column, so it keeps its name
  a_dist <- a
  a_dist$distance <- 1:3
  expect_error(
    join_overlap_left(a_dist, b, maxgap = 15, distance = TRUE),
    "already have one"
  )
  b_dist <- b
  b_dist$distance <- 9L
  expect_error(
    join_overlap_left(a, b_dist, maxgap = 15, distance = TRUE),
    "already have one"
  )

  # both sides have one, so the suffixes rename them
  target <- join_overlap_left(a_dist, b_dist, maxgap = 15, distance = TRUE)
  expect_identical(target$distance.x, c(1L, 1L, 2L, 2L, 3L))
  expect_identical(target$distance.y, c(9L, 9L, 9L, 9L, NA))
  expect_identical(target$distance, c(5L, 15L, 15L, 5L, NA))

  # without distance = TRUE the column is kept as it is
  target <- join_overlap_left(a_dist, b, maxgap = 15)
  expect_identical(target$distance, c(1L, 1L, 2L, 2L, 3L))
})

test_that("left overlap joins of IRanges add distance", {
  x <- ranges(a)
  y <- ranges(b)
  mcols(y) <- DataFrame(b_name = paste0("b", 1:4))
  target <- join_overlap_left(x, y, maxgap = 15, distance = TRUE)
  expect_identical(mcols(target)$b_name, c("b1", "b2", "b3", "b4", NA))
  expect_identical(mcols(target)$distance, c(5L, 15L, 15L, 5L, NA))

  # neither side has metadata columns
  target <- join_overlap_left(x, ranges(b), maxgap = 15, distance = TRUE)
  expect_identical(mcols(target)$distance, c(5L, 15L, 15L, 5L, NA))
  expect_identical(colnames(mcols(target)), "distance")
})
