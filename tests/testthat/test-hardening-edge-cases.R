##============================================================================##
## Taxon keys and spatial support ----
##============================================================================##

test_that("both EDGE contrasts use the same sites, grid and species order", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,c:2);")
  assessments <- data.frame(
    species = letters[1:3],
    category = c("CR", "EN", "VU")
  )
  occupied <- diag(3)
  colnames(occupied) <- assessments$species
  grid <- list(
    nrow = 2L,
    ncol = 3L,
    ext = c(0, 3000, 0, 2000),
    crs = "EPSG:3035",
    valid_cells = c(1L, 3L, 6L)
  )
  baseline <- fastbiodiv::biodiv_as_cube(occupied, grid_meta = grid)
  future <- fastbiodiv::biodiv_as_cube(occupied[3:1, ], grid_meta = grid)

  for (method in c("edge1", "edge2")) {
    compare_sites <- function(next_slice, current = baseline) {
      biodiv_edge(
        tree,
        assessments,
        cube = current,
        fut_cube = next_slice,
        method = method,
        n_pext_draws = 1L
      )$spatial
    }

    # An equivalent WKT and lossless numeric IDs describe the same cells.
    aligned <- future
    aligned$grid_meta$crs <- sf::st_crs(3035)$wkt
    aligned$grid_meta$valid_cells <- as.double(grid$valid_cells)
    scores <- compare_sites(aligned)
    expect_identical(scores[[2]], rev(scores[[1]]))
    expect_equal(scores[[3]], rev(scores[[1]]) - scores[[1]])
    expect_identical(compare_sites(occupied, occupied)[[3]], numeric(3))
    expect_error(compare_sites(occupied), "spatial")
    expect_error(compare_sites(baseline, occupied), "spatial")

    # Preserve row counts while varying each spatial attribute independently.
    for (ids in list(c(1, 2, 6), c(3, 1, 6))) {
      shifted <- future
      shifted$grid_meta$valid_cells <- ids
      expect_error(compare_sites(shifted), "ordered valid cells")
    }
    shifted <- future
    shifted$grid_meta$ext <- grid$ext + 1
    expect_error(compare_sites(shifted), "extent")
    shifted <- future
    shifted$grid_meta$crs <- "EPSG:3857"
    expect_error(compare_sites(shifted), "CRS")
    shifted <- future
    shifted$grid_meta$nrow <- 3L
    shifted$grid_meta$ncol <- 2L
    expect_error(compare_sites(shifted), "dimensions")
    shifted <- future
    shifted$species <- rev(shifted$species)
    expect_error(compare_sites(shifted), "species order")

    # Adjacent sparse IDs beyond signed 32-bit range must remain distinct.
    large <- baseline
    large$grid_meta$nrow <- large$grid_meta$ncol <- 50000L
    large$grid_meta$valid_cells <- c(1, 2, 2^31)
    shifted <- large
    shifted$grid_meta$valid_cells[3] <- 2^31 + 1
    expect_error(compare_sites(shifted, large), "ordered valid cells")

    # Conflicting assessments and repeat tips cannot define a unique join.
    conflicting <- rbind(
      assessments,
      data.frame(species = "a", category = "LC")
    )
    expect_error(
      biodiv_edge(tree, conflicting, method = method),
      "iucn_table.*unique"
    )
    for (key in c("a", "  ", NA_character_)) {
      labelled <- tree
      labelled$tip.label[2] <- key
      expect_error(
        biodiv_edge(labelled, assessments, method = method),
        "tip labels.*unique"
      )
      invalid <- assessments
      invalid$species[2] <- key
      expect_error(
        biodiv_edge(tree, invalid, method = method),
        "species IDs.*unique"
      )
      invalid <- future
      invalid$species[2] <- key
      expect_error(compare_sites(invalid), "unique|duplicate|blank|missing")
    }
  }
  expect_error(
    biodiv_edge(
      tree,
      assessments,
      method = "edge2",
      pext_map = c(a = .2, a = .5)
    ),
    "pext_map.*unique"
  )
})

##============================================================================##

##============================================================================##
## Climate correspondence and range ----
##============================================================================##

test_that("baseline order defines both climate dispatch paths", {
  grid <- terra::rast(
    nrows = 2,
    ncols = 3,
    xmin = 0,
    xmax = 3000,
    ymin = 0,
    ymax = 2000,
    crs = "EPSG:3035"
  )
  layers <- c(terra::setValues(grid, 1:6), terra::setValues(grid, 101:106))
  names(layers) <- c("temp C", "rain-mm")
  for (direction in c("forward", "both")) {
    velocity <- function(future, current = layers) {
      biodiv_climate_velocity(
        current,
        future,
        method = "analogue",
        direction = direction,
        tol = c(0.1, 0.2)
      )
    }
    reference <- velocity(layers)
    expect_true(all(reference$no_analogue_pct == 0))
    reordered <- velocity(layers[[2:1]])
    expect_identical(
      terra::values(reordered$raster),
      terra::values(reference$raster)
    )

    # Mixed, ambiguous and incomplete names are unsafe for per-variable tolerances.
    for (labels in list(
      c("temp C", "wind"),
      c("temp C", "temp C"),
      c("", "rain-mm")
    )) {
      invalid <- layers
      names(invalid) <- labels
      expect_error(velocity(invalid), "layer names")
      expect_error(velocity(layers, invalid), "layer names")
    }
    unnamed <- layers
    names(unnamed) <- c("", "")
    expect_identical(
      terra::values(velocity(unnamed, unnamed)$raster),
      terra::values(reference$raster)
    )
  }
  # The gradient uses the first matched baseline variable.
  expect_warning(
    gradient <- biodiv_climate_velocity(layers, layers[[2:1]]),
    "first layer"
  )
  expect_equal(as.numeric(terra::values(gradient$raster[[1]])), numeric(6))
  flat <- terra::setValues(grid, 1)
  warmed <- biodiv_climate_velocity(flat, flat + 1)
  expect_equal(as.numeric(terra::values(warmed$raster[[1]])), rep(200, 6))
  expect_error(
    biodiv_climate_velocity(flat, flat, min_grad_per_km = 0),
    "min_grad_per_km"
  )
  missing <- terra::setValues(grid, NA_real_)
  expect_error(
    biodiv_climate_velocity(missing, missing, method = "analogue"),
    "valid climate"
  )
  for (bad in c(Inf, NaN, 0)) {
    expect_error(biodiv_climate_velocity(flat, flat, dt_yr = bad), "dt_yr")
  }

  # The distance-only wrapper must retain the path calculated by MCE.
  exposure <- biodiv_mce(
    layers,
    layers[[2:1]],
    tol = 0.1,
    exact_per_cell = TRUE
  )
  distance <- biodiv_med(layers, layers, tol = 0.1, exact_per_cell = TRUE)
  expect_identical(
    terra::values(exposure$raster[["path_dist_km"]], mat = FALSE),
    terra::values(distance$raster[["med_km"]], mat = FALSE)
  )
})

test_that("both sigma transforms remain finite at the large-distance boundary", {
  distances <- c(0.999, 1, 1.001) * 1e150
  for (df in c(1L, 4L)) {
    sigma <- .fc_mahal_to_sigma(distances, df)
    radius <- .fc_sigma_to_mahal(distances, df)
    expect_true(all(is.finite(sigma) & is.finite(radius)))
    expect_equal(sigma / distances, rep(1, 3), tolerance = 1e-14)
    expect_equal(radius / distances, rep(1, 3), tolerance = 1e-14)
  }
})

##============================================================================##

##============================================================================##
## Circuit indexing and landscape barriers ----
##============================================================================##

test_that("directed edge capacity is checked before allocating any grid", {
  expect_equal(circuit_edge_capacity_cpp(16384L, 16384L, 8L), 2^31)
  expect_equal(circuit_edge_capacity_cpp(17000L, 17000L, 8L), 2312000000)
  expect_equal(
    circuit_edge_capacity_cpp(.Machine$integer.max, 1L, 4L),
    (2^31 - 1) * 4
  )
  expect_error(
    circuit_edge_capacity_cpp(65536L, 32768L, 8L),
    "cell index limit"
  )
  expect_error(
    circuit_solve_cpp(
      numeric(),
      65536L,
      32768L,
      numeric(),
      1,
      8L,
      1L,
      2L,
      FALSE
    ),
    "cell index limit"
  )
  expect_error(
    circuit_solve_cpp(c(1, 1), 1L, 2L, 1, 1, 4L, NA_integer_, 2L, FALSE),
    "Source cell indices"
  )
})

test_that("circuit and least-cost paths respect zero and missing barriers", {
  grid <- terra::rast(
    nrows = 1,
    ncols = 3,
    xmin = 0,
    xmax = 3000,
    ymin = 0,
    ymax = 1000,
    crs = "EPSG:3035"
  )
  for (solver in c("superposition_ic0", "pairwise_jacobi")) {
    circuit <- function(r) {
      biodiv_connectivity(
        resistance = r,
        method = "circuit",
        sources = 1,
        targets = 3,
        circuit_solver = solver
      )$circuit
    }
    expect_equal(
      circuit(terra::setValues(grid, 1))$diagnostics$r_eff,
      2000,
      tolerance = 1e-12
    )
    for (barrier in c(NA_real_, 0)) {
      surface <- terra::setValues(grid, c(1, barrier, 1))
      result <- circuit(surface)
      expect_equal(result$n_components, 2)
      expect_false(result$diagnostics$same_component)
      expect_identical(result$diagnostics$r_eff, Inf)
      path <- biodiv_connectivity(
        resistance = surface,
        sources = 1,
        targets = 3
      )$corridor
      expect_true(is.na(path$lcp_cost))
      expect_length(path$lcp_cells, 0)
    }
    expect_error(circuit(terra::setValues(grid, c(0, 1, 1))), "impassable")
  }
  isolated <- terra::setValues(grid, c(1, 0, 1))
  flow <- biodiv_connectivity(
    resistance = isolated,
    method = "omniscape",
    radius_cells = 2
  )
  expect_false(any(is.infinite(terra::values(flow$current))))
})

##============================================================================##

##============================================================================##
## Geographic distances, coverage and planning ----
##============================================================================##

test_that("geodesic distances take the short arc and grid paths flag the seam", {
  # Compare endpoints one degree apart at 20 degrees south, including the dateline.
  for (west in c(-75, -180, 500000)) {
    projected <- west > 0
    cells <- if (west == -180) 360L else 2L
    step <- if (projected) 1000 else 1
    south <- if (projected) 7800000 else -20.5
    grid <- terra::rast(
      nrows = 1,
      ncols = cells,
      xmin = west,
      xmax = west + cells * step,
      ymin = south,
      ymax = south + step,
      crs = if (projected) "EPSG:32718" else "EPSG:4326"
    )
    current <- terra::setValues(grid, replace(numeric(cells), 1, 1))
    future <- terra::setValues(grid, replace(numeric(cells), cells, 1))
    climate <- biodiv_climate_velocity(
      current,
      future,
      method = "analogue",
      tol = 0.01,
      dt_yr = 1
    )
    biotic <- biodiv_biotic_velocity(current, future, dt_yr = 1)
    km <- if (projected) {
      1
    } else {
      2 * 6371 * asin(cos(20 * pi / 180) * sin(pi / 360))
    }
    expect_equal(
      as.numeric(terra::values(climate$raster[[2]]))[1],
      km,
      tolerance = 0.001
    )
    expect_equal(biotic$per_species$fwd_median_km_yr, km, tolerance = 0.001)
    priority <- biodiv_prioritize(current)
    expect_equal(which(is.finite(priority$priority_rank)), 1L)
    surface <- terra::setValues(grid, 1)
    if (west == -180) {
      expect_warning(
        biodiv_connectivity(resistance = surface, sources = 1, targets = cells),
        "antimeridian.*projected CRS"
      )
    } else {
      lcp <- biodiv_connectivity(
        resistance = surface,
        sources = 1,
        targets = cells
      )
      expect_equal(lcp$corridor$lcp_cost / 1000, km, tolerance = 0.002)
    }
  }
})

test_that("small ranges stay local across the dateline and after projection", {
  points <- data.frame(
    species = "a",
    lon = c(179.9, -179.9, 179.9),
    lat = c(-20, -20, -19.9)
  )
  range <- biodiv_iucn_critb(points)
  expect_true(range$EOO_km2 > 100 && range$EOO_km2 < 125)
  expect_equal(range$AOO_km2, 12)
  projected <- sf::st_as_sf(points, coords = c("lon", "lat"), crs = 4326) |>
    sf::st_transform(32760) |>
    sf::st_coordinates()
  points[, c("lon", "lat")] <- projected
  metric <- biodiv_iucn_critb(points, crs_in = 32760)
  expect_equal(metric$EOO_km2, range$EOO_km2, tolerance = 1e-8)
  for (n in 1:2) {
    few <- biodiv_iucn_critb(points[seq_len(n), ], crs_in = 32760)
    expect_true(is.na(few$EOO_km2))
    expect_equal(few$AOO_km2, 4 * n)
  }
})

test_that("empty coverage and infeasible incumbents are distinguishable", {
  expect_equal(biodiv_prioritize(matrix(1, 1, 1))$metadata$n_occupied_cells, 1)
  empty <- biodiv_prioritize(matrix(0, 3, 1))
  expect_true(all(is.na(empty$priority_rank)))
  expect_equal(empty$metadata$n_occupied_cells, 0)
  expect_error(
    biodiv_prioritize(matrix(1, 2, 1), cell_cost = c(0, 1)),
    "cell_cost"
  )
  expect_error(biodiv_prioritize(matrix(1, 2, 1), budget = 0), "budget")

  # No budget argument is accepted by the ranking engine. Check feasibility
  # and an empty protected set at the separate solver audit boundary.
  units <- data.frame(
    pu_id = c("a", "b"),
    area_km2 = 1,
    eligible = TRUE,
    mandatory = FALSE
  )
  features <- data.frame(feature_id = "oak", target = 1)
  problem <- list(
    units = units,
    features = features,
    amount = matrix(0, 2, 1, dimnames = list(units$pu_id, "oak"))
  )
  sol <- list(
    selected = c(a = FALSE, b = FALSE),
    features = features,
    feasible = FALSE,
    solver_status = "infeasible"
  )
  expect_error(cons_audit_milp_solution(sol, problem), "feasible incumbent")
  sol$feasible <- TRUE
  sol$solver_status <- "timeout"
  audit <- cons_audit_milp_solution(sol, problem)
  expect_true(audit$provisional)
  expect_equal(audit$n_unmet_targets, 1)
  expect_equal(audit$area_km2, 0)
  comparison <- cons_compare_caz_milp(c(a = 1, b = 0), audit)
  expect_true(is.na(comparison$area_matched_jaccard))
  problem$units$area_km2[1] <- 0
  expect_error(cons_audit_milp_solution(sol, problem), "physical areas")
})

##============================================================================##

##============================================================================##
## Session state and file handling ----
##============================================================================##

test_that("the installed OpenMP diagnostic leaves the RNG untouched", {
  original <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(
    {
      if (!is.null(original)) {
        assign(".Random.seed", original, envir = globalenv())
      } else if (
        exists(".Random.seed", envir = globalenv(), inherits = FALSE)
      ) {
        rm(".Random.seed", envir = globalenv())
      }
    },
    add = TRUE
  )
  if (!is.null(original)) {
    rm(".Random.seed", envir = globalenv())
  }
  enabled <- fastcons_has_openmp()
  absent <- !exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  expect_true(absent)
  expect_type(enabled, "logical")
  set.seed(97)
  before <- get(".Random.seed", globalenv())
  invisible(fastcons_has_openmp())
  expect_identical(get(".Random.seed", globalenv()), before)
})

test_that("spatial files and decimal-comma output preserve values", {
  folder <- tempfile("site \u03b4\u03bf\u03ba\u03b9\u03bc\u03ae ")
  dir.create(folder)
  old <- options(OutDec = ",")
  on.exit(options(old), add = TRUE)
  grid <- terra::rast(nrows = 2, ncols = 2, crs = "EPSG:3035")
  path <- file.path(folder, "site data.tif")
  terra::writeRaster(terra::setValues(grid, c(1.5, 2, 3, 4)), path)
  expect_identical(format(1.5), "1,5")
  expect_equal(as.numeric(terra::values(terra::rast(path)))[1], 1.5)
  expect_error(biodiv_iucn_projected(data.frame(loss = 10)), "PercLoss")
})

##============================================================================##
