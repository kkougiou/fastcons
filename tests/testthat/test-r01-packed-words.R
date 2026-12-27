test_that("C17: conservation kernels read and write little-endian packed words", {
  occupancy <- as.raw(c(1L, 1L, rep(0L, 5L), 128L, 1L, rep(0L, 7L),
                        2L, 2L, rep(0L, 14L)))
  expect_identical(fastcons:::sum_edge_bitset_cpp(occupancy, 2, 65L, seq_len(65)),
                   c(139, 12))
  expect_identical(fastcons:::pack_edge_desc_u64_cpp(
    list(c(1L, 9L, 64L, 65L), c(2L, 10L)), 65L
  ), occupancy)

  branches <- fastcons:::pack_edge_desc_u64_cpp(list(65L, 64L, 2L), 65L)
  expected_branches <- as.raw(c(3L, rep(0L, 7L), 4L, rep(0L, 7L)))
  expect_identical(fastcons:::build_branch_bits_u64_cpp(occupancy, 2, 65L, branches, 3L),
                   expected_branches)

  dirty <- occupancy
  dirty[9L] <- as.raw(3L)
  expect_error(fastcons:::sum_edge_bitset_cpp(dirty, 2, 65L, seq_len(65)), "padding bits")
})

test_that("C17: native code uses byte access at the R raw-vector boundary", {
  source <- testthat::test_path("..", "..", "src")
  skip_if_not(dir.exists(source), "Requires the package source checkout")
  files <- list.files(source, pattern = "\\.(cpp|h)$", full.names = TRUE)
  cast <- "reinterpret_cast\\s*<[^>]*uint64_t[^>]*>\\s*\\(\\s*RAW(?:_RO)?\\("
  unsafe <- vapply(files, function(path) {
    code <- paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    grepl(cast, code, perl = TRUE)
  }, logical(1))
  expect_length(files[unsafe], 0L)
})
