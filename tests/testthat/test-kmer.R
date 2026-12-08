test_that("k-mer similarity compares k-mers, not count distributions", {
  set.seed(1)
  base <- paste(sample(c("A", "C", "G", "T"), 300, TRUE), collapse = "")
  mut <- base; substr(mut, 100, 110) <- "AAAAAAAAAAA"
  shuffled <- paste(sample(strsplit(base, "")[[1]]), collapse = "")
  s <- Biostrings::DNAStringSet(c(base = base, mut = mut, shuf = shuffled))
  sim <- kmer_similarity(s, k = 6)
  expect_equal(unname(diag(sim)), c(1, 1, 1))
  expect_gt(sim["base", "mut"], sim["base", "shuf"])
  expect_lt(sim["base", "shuf"], 0.3)
  d <- kmer_distance(s)
  expect_true(isSymmetric(d))
})
