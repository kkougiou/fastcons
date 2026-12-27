test_that("biodiv_refugia_index matches exact mathematical definitions across SpatRaster and numeric inputs", {
  r1 <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10, ymin = 0, ymax = 10)
  r2 <- r1
  v1 <- seq(1, 100); v1[5] <- NA_real_
  v2 <- seq(100, 1); v2[5] <- NA_real_
  terra::values(r1) <- v1
  terra::values(r2) <- v2

  ref <- biodiv_refugia_index(list(richness = r1, velocity = r2),
                              weights = c(0.6, 0.4), direction = c(1, -1), method = "minmax")
  expect_s3_class(ref, "biodiv_refugia")
  expect_s4_class(ref$index, "SpatRaster")
  iv <- terra::values(ref$index, mat = FALSE)
  expect_true(is.na(iv[5]))
  expect_equal(iv[100], 1.0, tolerance = 1e-12)
  expect_equal(iv[1],   0.0, tolerance = 1e-12)

  ref_rk <- biodiv_refugia_index(data.frame(a = v1, b = v2), direction = c(1, -1), method = "rank", na_rm = TRUE)
  expect_s3_class(ref_rk, "biodiv_refugia")
  expect_true(is.na(ref_rk$index[5]))
  expect_equal(ref_rk$index[100], 1.0, tolerance = 1e-12)
})
