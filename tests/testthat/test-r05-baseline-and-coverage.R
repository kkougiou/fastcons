test_that("all box outputs use the SD of the same complete baseline cells", {
  grid <- terra::rast(nrows = 1L, ncols = 3L, xmin = 0, xmax = 3000,
                      ymin = 0, ymax = 1000, crs = "EPSG:3857")
  baseline <- c(terra::setValues(grid, c(0, 1, 100)), terra::setValues(grid, c(0, 1, NA)))
  future <- c(terra::setValues(grid, c(0, 1, 100)), terra::setValues(grid, c(0, 1, 2)))
  forward <- biodiv_climate_velocity(baseline, future, method = "analogue", max_dist_km = 10)
  both <- biodiv_climate_velocity(baseline, future, method = "analogue", direction = "both",
                                  max_dist_km = 10)
  available <- biodiv_climate_velocity(baseline, future, method = "analogue",
                                       max_dist_km = 10, return_availability = TRUE)

  expected <- rep(0.25 * stats::sd(c(0, 1)), 2L)
  expect_identical(unname(forward$metadata$tol), expected)
  expect_identical(forward$metadata$tol, both$metadata$tol)
  expect_identical(forward$metadata$tol, available$metadata$tol)
  expect_identical(unname(terra::values(forward$raster)[, 1L]),
                   unname(terra::values(both$raster)[, 1L]))
})

test_that("priority batching uses valid cells and representation uses occupied cells", {
  community <- matrix(0, 10000L, 2L, dimnames = list(NULL, c("a", "b")))
  community[1:50, "a"] <- 1
  community[51:100, "b"] <- 1
  priority <- biodiv_prioritize(community)

  expect_identical(priority$metadata$warp_factor, 20L)
  expect_equal(priority$metadata$n_valid_cells, 10000)
  expect_equal(priority$metadata$n_occupied_cells, 100)
  expect_equal(sum(is.finite(priority$priority_rank)), 100)
  expect_equal(priority$curves$mean_prop[priority$curves$pct_protected == 10], 0.1)
})
