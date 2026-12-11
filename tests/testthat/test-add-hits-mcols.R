test_that("add_hits_mcols() refuses every clashing column", {
  left <- as_granges(data.frame(seqnames = "chr1", start = 1:2, width = 2,
                                a = 1:2, b = 3:4))
  hits <- S4Vectors::Hits(1:2, 1:2, 2, 2, a = 5:6, b = 7:8)
  expect_error(
    plyranges:::add_hits_mcols(left, hits, c("a", "b")),
    "already exist in input: a, b"
  )
  res <- plyranges:::add_hits_mcols(left, hits, c(a2 = "a", b2 = "b"))
  expect_identical(res$b2, 7:8)
})
