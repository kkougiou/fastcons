.reference_grid <- function(rows = 4L, columns = 5L, cell_width = 1000, cell_height = 1000) {
  terra::rast(nrows = rows, ncols = columns, xmin = 500000,
              xmax = 500000 + columns * cell_width, ymin = 4000000,
              ymax = 4000000 + rows * cell_height, crs = "EPSG:32634")
}

.reference_layer <- function(template, values, label = "climate") {
  layer <- terra::setValues(terra::rast(template), values)
  names(layer) <- label
  layer
}

test_that("Ramonda 1: a distinct second climate variable changes analogue selection", {
  grid <- .reference_grid()
  climate <- .reference_layer(grid, rep(5.0, terra::ncell(grid)), "temperature")
  moisture <- .reference_layer(grid, seq_len(terra::ncell(grid)), "moisture")
  flipped <- .reference_layer(grid, rev(seq_len(terra::ncell(grid))), "moisture")
  cur <- c(climate, moisture)
  identical_climate <- biodiv_multidim_velocity(cur, cur, elapsed_years = 60,
                                                 tol = 0.05, direction = "both")
  shifted <- biodiv_multidim_velocity(cur, c(climate, flipped), elapsed_years = 60,
                                       tol = 0.05, direction = "both")
  expect_true(all(terra::values(identical_climate$raster[["fwd_dist_km"]]) == 0))
  expect_true(any(terra::values(shifted$raster[["fwd_dist_km"]]) > 0))
  expect_true(any(terra::values(shifted$raster[["bwd_dist_km"]]) > 0))
})

test_that("Ramonda 2: projected gradients use the specified time horizon", {
  grid <- .reference_grid()
  cells <- seq_len(terra::ncell(grid))
  linear_climate <- terra::colFromCell(grid, cells)
  cur <- .reference_layer(grid, linear_climate)
  fut <- .reference_layer(grid, linear_climate + 2.0)
  for (years in c(60, 90, 100)) {
    result <- biodiv_multidim_velocity(cur, fut, elapsed_years = years, method = "gradient")
    gradient <- terra::values(result$raster[["velocity_km_yr"]], mat = FALSE)
    expect_equal(gradient[7L], 2.0 / years, tolerance = 1e-14)
  }
  expect_error(biodiv_multidim_velocity(cur, fut), "elapsed_years")
})

test_that("Ramonda 3: single climate layers and mixed unit analogue searches have explicit no-analogue values", {
  grid <- .reference_grid()
  values <- seq_len(terra::ncell(grid))
  cur <- .reference_layer(grid, values)
  fut <- .reference_layer(grid, values + 100)
  result <- biodiv_multidim_velocity(cur, fut, 60, tol = 0.01)
  expect_identical(result$no_analog_pct, 100)
  expect_true(all(is.na(terra::values(result$raster[["dist_km"]]))))
  shifted <- .reference_layer(grid, rev(values))
  small <- c(cur, .reference_layer(grid, values / 100, "moisture"))
  small_future <- c(shifted, .reference_layer(grid, rev(values) / 100, "moisture"))
  large <- c(cur, .reference_layer(grid, values * 1000, "moisture"))
  large_future <- c(shifted, .reference_layer(grid, rev(values) * 1000, "moisture"))
  f <- biodiv_multidim_velocity(small, small_future, 60, tol = 0.05)
  g <- biodiv_multidim_velocity(large, large_future, 60, tol = 0.05)
  expect_identical(terra::values(f$raster), terra::values(g$raster))
})

test_that("Ramonda 4: temporal stacks validate their geometry and time points", {
  grid <- .reference_grid()
  cur <- .reference_layer(grid, seq_len(terra::ncell(grid)))
  expect_error(biodiv_climate_stability(cur), "at least 2")
  expect_error(biodiv_climate_stability(c(cur, cur), times = c(0, 0)), "strictly monotonic")
  expect_error(biodiv_biotic_velocity(cur, mode = "distribution"), "time slices")
  expect_error(biodiv_biotic_velocity(c(cur, cur), mode = "distribution", times = c(2, 1)),
               "strictly increasing")
})

test_that("Ramonda 5: rectangular grids support elevation and directional quantiles", {
  grid <- .reference_grid(3L, 6L)
  a <- .reference_layer(grid, replace(numeric(18), 8:9, 1.0))
  b <- .reference_layer(grid, replace(numeric(18), 9:10, 1.0))
  dem <- .reference_layer(grid, 10 * seq_len(18))
  result <- biodiv_biotic_velocity(a, b, mode = "distribution", elevation = dem,
                                   times = c(0, 10), area_weight = FALSE)$summary
  expect_equal(result$elev_q50_vel, 1.0, tolerance = 1e-14)
  expect_equal(result$ew_q50_vel, 0.1, tolerance = 1e-14)
  expect_equal(result$ns_q50_vel, 0.0, tolerance = 1e-14)
})

test_that("Ramonda 6: blank outer margins retain exact pixel distances and alignment", {
  grid <- .reference_grid(5L, 8L)
  a <- rep(NA_real_, 40)
  b <- a
  a[c(11L, 12L, 19L, 20L)] <- c(1, 0, 0, 0)
  b[c(11L, 12L, 19L, 20L)] <- c(0, 0, 0, 1)
  cur <- .reference_layer(grid, a)
  fut <- .reference_layer(grid, b)
  streamed <- biodiv_biotic_velocity(cur, fut, dt_yr = 20)
  retained <- biodiv_biotic_velocity(cur, fut, dt_yr = 20, keep_species_matrices = TRUE)
  expect_true(terra::compareGeom(streamed$raster[[1L]], grid))
  expect_identical(terra::values(streamed$raster), terra::values(retained$raster))
  expect_equal(terra::values(streamed$raster[["fwd_vel_median"]])[11L], sqrt(2) / 20,
               tolerance = 1e-14)
})

test_that("Ramonda 7: weighted DEM quantiles invert the CDF and preserve the ordinary median", {
  grid <- .reference_grid()
  dem <- .reference_layer(grid, c(20, 100, 400, 900, rep(5, 16)))
  cur <- .reference_layer(grid, c(1, 1, 1, 1, rep(0, 16)))
  fut <- .reference_layer(grid, c(0.1, 0.1, 0.7, 0.1, rep(0, 16)))
  result <- biodiv_biotic_velocity(cur, fut, mode = "distribution", elevation = dem,
                                   area_weight = FALSE)$summary
  expect_identical(result$elev_q50_from, stats::median(c(20, 100, 400, 900)))
  expect_identical(result$elev_q50_to, 400)
  expect_true(result$elev_q50_to >= 20 && result$elev_q50_to <= 900)
})

test_that("Ramonda 8: shared finite masks govern all distribution measures", {
  grid <- .reference_grid()
  cur <- .reference_layer(grid, c(1, 1, rep(NA_real_, 18)))
  fut <- .reference_layer(grid, c(1, NA, rep(1, 18)))
  expect_warning(
    result <- biodiv_biotic_velocity(cur, fut, mode = "distribution", area_weight = FALSE)$summary,
    "NA masks differ"
  )
  expect_identical(result$prop_shared_not_na, 1 / 20)
  expect_identical(result$centroid_dist_km, 0.0)
  expect_identical(result$schoener_D, 1.0)
  expect_identical(result$warren_I, 1.0)
  expect_true(is.na(result$pearson_r))
})

test_that("distribution longitude quantiles and centroid cross the dateline eastward", {
  grid <- terra::rast(nrows = 1L, ncols = 4L, xmin = -180, xmax = 180, ymin = -1,
                      ymax = 1, crs = "EPSG:4326")
  cur <- .reference_layer(grid, c(0, 0, 0, 1))
  fut <- .reference_layer(grid, c(1, 0, 0, 0))
  result <- biodiv_biotic_velocity(cur, fut, mode = "distribution")$summary
  expect_true(result$ew_shift_km > 0)
  expect_true(result$ew_q50_vel > 0)
  expect_equal(result$ew_q50_vel, result$ew_vel, tolerance = 1e-14)
})

test_that("Taygetos 1: collinear climate covariance is diagnosed and PCA preserves overlap", {
  grid <- .reference_grid()
  values <- seq_len(terra::ncell(grid))
  cur <- c(.reference_layer(grid, values, "temperature"),
           .reference_layer(grid, values + 1e-5 * sin(values), "seasonality"))
  fut <- c(cur[[1L]], cur[[2L]] + 0.03)
  names(fut) <- names(cur)
  expect_warning(
    raw <- biodiv_climate_velocity(cur, fut, method = "analogue", metric = "mahalanobis",
                                    ridge = 0.0, tol = 0.1),
    "kappa.*exceeds"
  )
  expect_warning(
    pca <- biodiv_climate_velocity(cur, fut, method = "analogue", metric = "mahalanobis",
                                    cov_mode = "pca", tol = 0.1),
    "kappa.*exceeds"
  )
  expect_identical(raw$no_analogue_pct, 100)
  expect_identical(pca$no_analogue_pct, 0)
  expect_identical(pca$metadata$whitening$components, 1L)
})

test_that("Taygetos 3: climate representativeness uses the same baseline reference under warming", {
  grid <- .reference_grid(4L, 6L)
  values <- as.vector(outer(c(-3, -1, 1, 3), c(-0.2, 0.2, -0.3, 0.3, -0.1, 0.1), "+"))
  moisture <- rep(c(10, 16, 11, 15, 13, 14), each = 4L)
  cur <- c(.reference_layer(grid, values, "temperature"), .reference_layer(grid, moisture, "moisture"))
  future <- function(warming) c(.reference_layer(grid, values + warming, "temperature"), cur[[2L]])
  polygons <- terra::as.polygons(terra::ext(grid), crs = terra::crs(grid))
  lower <- biodiv_climate_rep(cur, future(2), polygons, ridge = 0, n_threads = 1L)
  expect_s3_class(lower, "biodiv_climate_rep")
  higher <- biodiv_climate_rep(cur, future(4), polygons, ridge = 0, n_threads = 2L)
  repeat_lower <- biodiv_climate_rep(cur, future(2), polygons, ridge = 0, n_threads = 2L)
  cm <- cbind(values, moisture)
  reference <- sqrt(stats::mahalanobis(cbind(values + 2, moisture), colMeans(cm), stats::cov(cm)))
  expect_lt(max(abs(terra::values(lower$distance_future)[, 1L] - reference)), 1e-12)
  expect_identical(terra::values(lower$raster), terra::values(repeat_lower$raster))
  expect_identical(lower$summary$cutoff, higher$summary$cutoff)
  expect_lte(higher$summary$retention_pct, lower$summary$retention_pct)
  expect_error(biodiv_climate_rep(cur, future(2), polygons, cov_mode = "pooled"), "arg")
})

test_that("Taygetos 4: dense candidate searches are indexed and unbounded pair growth is guarded", {
  n <- 101L
  grid <- .reference_grid(n, n)
  cur <- .reference_layer(grid, rep(1.0, n * n))
  expect_error(
    biodiv_climate_velocity(cur, cur, method = "analogue", metric = "euclidean"),
    "candidate pairs after indexing"
  )
  result <- biodiv_climate_velocity(cur, cur, method = "analogue", metric = "euclidean",
                                     max_dist_km = 1.01, return_availability = TRUE)
  expect_true(all(terra::values(result$raster[["dist_km"]]) == 0))
  center <- terra::cellFromRowCol(grid, 50L, 50L)
  expect_identical(terra::values(result$raster[["analog_count"]])[center], 5.0)
})

test_that("a binding distance limit preserves the shorter costly path through a shared junction", {
  path_search <- getFromNamespace("vocc_barrier_mce_cpp", "fastcons")
  query <- target <- matrix(NA_real_, 15L, 1L)
  query[6L, 1L] <- target[10L, 1L] <- 0.0
  traversal <- matrix(0.0, 15L, 1L)
  traversal[7:8, 1L] <- 20.0
  run <- function(exact, limit) {
    path_search(query, target, traversal, as.numeric(traversal), rep(1.0, 15L),
                3L, 5L, rep(1000, 3L), 1000, tol = 0.1, bin_tol = 0.1,
                metric_code = 1L, mode_mce = TRUE, exact_per_cell = exact,
                max_dist_km = limit, base_step_cost = 0.0)
  }
  for (exact in c(TRUE, FALSE)) {
    short <- run(exact, 4)
    unbounded <- run(exact, 100)
    expect_identical(short$mce[6L], 40.0)
    expect_identical(short$path_dist_km[6L], 4.0)
    expect_identical(unbounded$mce[6L], 0.0)
    expect_gt(unbounded$path_dist_km[6L], 4.0)
  }
})

test_that("functional refugia reuse one velocity per model across thresholds", {
  grid <- .reference_grid()
  cur <- .reference_layer(grid, replace(numeric(20), c(8L, 9L), 1.0), "taxon")
  first <- .reference_layer(grid, replace(numeric(20), c(8L, 10L), 1.0), "taxon")
  second <- .reference_layer(grid, replace(numeric(20), c(8L, 11L), 1.0), "taxon")
  result <- biodiv_functional_refugia(cur, list(a = first, b = second),
                                      dispersal_km_yr = c(0, 0.2), dt_yr = 10)
  expect_s3_class(result, "biodiv_functional_refugia")
  expect_length(result$models, 2L)
  expect_length(result$consensus, 2L)
  expect_identical(terra::values(result$consensus[[1L]][["modal_class"]])[8L], 1L)
  expect_identical(terra::values(result$consensus[[2L]][["agreement"]])[8L], 1)
  edt <- biodiv_biotic_velocity(cur, first, dt_yr = 10, distance = "geodesic")
  kd <- biodiv_biotic_velocity(cur, first, dt_yr = 10, distance = "kd_tree")
  expect_equal(terra::values(kd$raster), terra::values(edt$raster), tolerance = 1e-14)
})
