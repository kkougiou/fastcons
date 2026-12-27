test_that("P21: .fc_mahal_to_sigma and .fc_sigma_to_mahal guard huge finite values against binary64 squaring overflow", {
  f_to_sig <- fastcons:::.fc_mahal_to_sigma
  f_to_mah <- fastcons:::.fc_sigma_to_mahal

  # Exact identity at df = 1 across small, moderate, and huge finite inputs
  vals <- c(0, 0.5, 2.5, 12.0, 1e100, 1e200, 1e300)
  s1 <- f_to_sig(vals, df = 1L)
  expect_true(all(is.finite(s1)))
  expect_equal(s1[1:4], vals[1:4], tolerance = 1e-12)
  expect_identical(s1[6:7], vals[6:7])

  # Multi-df remains finite and asymptotically exact above 1e150
  s4 <- f_to_sig(c(0, 3.0, 1e200, NA_real_, Inf), df = 4L)
  expect_identical(s4[1L], 0)
  expect_true(is.finite(s4[2L]) && s4[2L] > 0)
  expect_identical(s4[3L], 1e200)
  expect_true(is.na(s4[4L]))
  expect_true(is.na(s4[5L]))

  # Inverse .fc_sigma_to_mahal is also overflow-free for huge finite thresholds
  m1 <- f_to_mah(c(0, 2.5, 1e200), df = 1L)
  expect_true(all(is.finite(m1)))
  expect_equal(m1[1:2], c(0, 2.5), tolerance = 1e-12)
  expect_identical(m1[3L], 1e200)

  m4 <- f_to_mah(c(1.0, 1e200), df = 4L)
  expect_true(all(is.finite(m4)))
  expect_equal(f_to_sig(m4[1L], df = 4L), 1.0, tolerance = 1e-12)
  expect_identical(m4[2L], 1e200)
})
