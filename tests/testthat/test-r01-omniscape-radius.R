test_that("C22: large Omniscape radii cover a small grid without overflow", {
  resistance <- terra::rast(
    nrows = 1, ncols = 3, xmin = 0, xmax = 3000,
    ymin = 0, ymax = 1000, crs = "EPSG:3035"
  )
  terra::values(resistance) <- c(1, 1, 1)
  source <- terra::rast(resistance)
  terra::values(source) <- c(1, 5, 1)

  for (radius in c(46341L, .Machine$integer.max)) {
    result <- biodiv_connectivity(
      resistance = resistance, method = "omniscape", radius_cells = radius,
      source_strength = source, compute_null = TRUE, tol = 1e-10
    )
    expect_true(result$circuit$all_converged)
    expect_equal(terra::values(result$current[["current"]], mat = FALSE),
                 c(11 / 3, 7, 11 / 3), tolerance = 1e-8)
  }
  expect_error(
    biodiv_connectivity(resistance = resistance, method = "omniscape",
                        radius_cells = as.double(.Machine$integer.max) + 1),
    "radius_cells.*integer range"
  )
})
