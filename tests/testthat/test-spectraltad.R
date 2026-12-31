data("rao_chr20_25_rep")

test_that("TAD calling works", {
  tads <- quietly(SpectralTAD(rao_chr20_25_rep, "chr20"))
  expect_equal(nrow(tads$Level_1), 170)
})

test_that("leading eigenvectors are the largest, not the largest in magnitude", {
  eig <- get_eigs(diag(c(-3, 2, 1)), NEig = 2)
  expect_equal(eig$values, c(2, 1))
  expect_equal(abs(eig$vectors), cbind(c(0, 1, 0), c(0, 0, 1)))
})

test_that("bins next to unmapped regions are not skipped", {
  sizes <- rep(c(14, 18, 12, 20), 5)
  set.seed(2)
  gaps <- sort(sample(sum(sizes), round(sum(sizes) * .2)))
  tads <- quietly(SpectralTAD(simulate_tads(sizes, gaps), "chr1", window_size = 25))
  expect_gt(sum(widths(tads$Level_1)) / sum(sizes), .9)
})
