context("mutate")

test_that("mutate keeps a base list as one column (#91)", {
  gr <- GRanges(c("chr1:25-30", "chr1:101"))
  gr$letter <- CharacterList(list("a", c("b", "c")))
  as_list <- list("a", c("b", "c"))

  # replace an existing column
  target <- mutate(gr, letter = as(letter, "list"))
  expect_identical(colnames(mcols(target)), "letter")
  expect_identical(target$letter, as_list)

  # add a new column
  target <- mutate(gr, l2 = as(letter, "list"))
  expect_identical(colnames(mcols(target)), c("letter", "l2"))
  expect_identical(target$l2, as_list)

  # no mcols before the mutate
  target <- mutate(granges(gr), l2 = as_list)
  expect_identical(target$l2, as_list)

  # IRanges
  ir <- ranges(gr)
  target <- mutate(ir, l2 = as_list)
  expect_identical(mcols(target)$l2, as_list)
})

test_that("mutate recycles length one values and keeps column order", {
  gr <- GRanges(c("chr1:1-10", "chr1:21-30"), a = 1:2, b = 3:4)
  target <- mutate(gr, b = 0L, c = "x", a = a + 1L)
  expect_identical(colnames(mcols(target)), c("a", "b", "c"))
  expect_identical(target$a, 2:3)
  expect_identical(target$b, c(0L, 0L))
  expect_identical(target$c, c("x", "x"))
})
