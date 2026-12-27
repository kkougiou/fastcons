r04_velocity_grid <- function(values, name = "a", rows = 1L) {
  columns <- length(values) %/% rows
  r <- terra::rast(nrows = rows, ncols = columns, xmin = 0, xmax = 1000 * columns,
                   ymin = 0, ymax = 1000 * rows, crs = "EPSG:3035")
  terra::values(r) <- values
  names(r) <- name
  r
}

test_that("C03: future taxon layers align by unique names", {
  current <- c(r04_velocity_grid(c(1, 0, 0), "a"), r04_velocity_grid(c(0, 0, 1), "b"))
  future <- c(r04_velocity_grid(c(0, 1, 0), "a"), r04_velocity_grid(c(0, 0, 1), "b"))
  for (dense in c(TRUE, FALSE)) {
    aligned <- biodiv_biotic_velocity(current, future, keep_species_matrices = dense)
    reversed <- biodiv_biotic_velocity(current, future[[c("b", "a")]], keep_species_matrices = dense)
    expect_identical(reversed$per_species, aligned$per_species)
    expect_equal(reversed$per_species$fwd_mean_km_yr, c(0.02, 0))
  }
  duplicate <- future
  names(duplicate) <- c("a", "a")
  expect_error(biodiv_biotic_velocity(current, duplicate), "same unique species names")
})

test_that("C18: barrier costs and physical dispersal use separate units", {
  current <- r04_velocity_grid(c(1, 0))
  future <- r04_velocity_grid(c(0, 1))
  resistance <- r04_velocity_grid(c(10, 10), "resistance")
  velocity <- biodiv_biotic_velocity(current, future, resistance = resistance,
                                    max_dist_km = 2, dt_yr = 50, keep_species_matrices = TRUE)
  expect_equal(velocity$per_species$fwd_mean_km_yr, 0.02)
  expect_equal(velocity$per_species$bwd_mean_km_yr, 0.02)
  expect_equal(velocity$per_species$fwd_mean_resistance_km, 10)
  expect_equal(velocity$per_species$bwd_mean_resistance_km, 10)
  refugia <- biodiv_biotic_refugia(velocity, disp_limit_km_yr = 0.025)
  expect_identical(refugia$per_species$stepping_stone, 1L)

  current <- r04_velocity_grid(replace(numeric(9L), 4L, 1), rows = 3L)
  future <- r04_velocity_grid(replace(numeric(9L), 6L, 1), rows = 3L)
  resistance <- r04_velocity_grid(replace(rep(1, 9L), 5L, 100), "resistance", rows = 3L)
  short <- biodiv_biotic_velocity(current, future, resistance = resistance, max_dist_km = 2)
  cheap <- biodiv_biotic_velocity(current, future, resistance = resistance, max_dist_km = 3)
  expect_equal(short$per_species$fwd_mean_km_yr, 2 / 50)
  expect_equal(short$per_species$fwd_mean_resistance_km, 101)
  expect_equal(cheap$per_species$fwd_mean_km_yr, 2 * sqrt(2) / 50)
  expect_equal(cheap$per_species$fwd_mean_resistance_km, 2 * sqrt(2))
})

test_that("C19: all-NA future coverage yields indeterminate outcomes", {
  current <- r04_velocity_grid(c(1, 0, 0))
  future <- r04_velocity_grid(rep(NA_real_, 3L))
  for (dense in c(TRUE, FALSE)) {
    velocity <- biodiv_biotic_velocity(current, future, keep_species_matrices = dense)
    result <- velocity$per_species
    expect_identical(result$assessment_status, "indeterminate")
    expect_equal(result$n_current_observed, 3)
    expect_equal(result$n_future_observed, 0)
    expect_equal(result$n_common_observed, 0)
    expect_equal(result$n_future_missing_on_current, 3)
    expect_identical(result$extinct_flag, NA)
    expect_true(is.na(terra::values(velocity$raster[["fwd_unreachable_frac"]], mat = FALSE)[1L]))
  }
  refugia <- biodiv_biotic_refugia(current, fut = future, disp_limit_km_yr = 0.025)
  expect_identical(refugia$per_species$assessment_status, "indeterminate")
  expect_identical(refugia$per_species$lost_isolated, NA_integer_)
  expect_identical(refugia$per_species$indeterminate, 1L)
  expect_equal(terra::values(refugia$raster[["indeterminate"]], mat = FALSE)[1L], 1)
})

test_that("C20: binned zero matches are recomputed against the focal cell", {
  current <- matrix(c(0.1, 0.9), ncol = 1L)
  future <- matrix(c(1.3, 4), ncol = 1L)
  compute <- function(exact) {
    fastcons:::vocc_barrier_mce_cpp(
      q_mat = current, t_mat = future, trav_mat = current, thermal_trav = current[, 1L],
      res_grid = c(1, 1), H = 1L, W = 2L, dx_row_m = 1000, dy_m = 1000,
      tol = 1, bin_tol = 1, metric_code = 0L, mode_mce = TRUE, exact_per_cell = exact
    )
  }
  binned <- compute(FALSE)
  exact <- compute(TRUE)
  expect_identical(binned$no_analogue, c(TRUE, FALSE))
  expect_identical(binned$no_analogue, exact$no_analogue)
  expect_true(is.na(binned$mce[1L]))
  expect_true(is.na(binned$path_dist_km[1L]))
  expect_equal(binned$path_dist_km[2L], 1)
  expect_identical(binned$approximate_match, c(NA, TRUE))
  expect_identical(exact$approximate_match, c(NA, FALSE))
})
