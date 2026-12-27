test_that("biodiv_connectivity validates directions, disp_dist_m, and total_landscape_area", {
  r <- terra::rast(nrows = 4L, ncols = 4L, xmin = 0, xmax = 400, ymin = 0, ymax = 400, crs = "EPSG:32634")
  terra::values(r) <- c(
    1, 0, 0, 0,
    0, 1, 0, 0,
    0, 0, 0, 0,
    0, 0, 0, 0
  )
  expect_error(biodiv_connectivity(habitat = r, directions = 6L), "4L or 8L")
  expect_error(biodiv_connectivity(habitat = r, directions = NA_integer_), "4L or 8L")
  expect_error(biodiv_connectivity(habitat = r, disp_dist_m = 0), "positive finite")
  expect_error(biodiv_connectivity(habitat = r, disp_dist_m = -50), "positive finite")
  expect_error(biodiv_connectivity(habitat = r, disp_dist_m = NA_real_), "positive finite")
  expect_error(biodiv_connectivity(habitat = r, disp_dist_m = Inf), "positive finite")
  expect_error(biodiv_connectivity(habitat = r, total_landscape_area = -1), "positive finite")
  expect_error(biodiv_connectivity(habitat = r, total_landscape_area = Inf), "positive finite")

  expect_error(
    fastcons:::patch_connectivity_cpp(
      rep(1L, 16L), rep(0.01, 16L), 4L, 4L, rep(100, 4L), 100, numeric(0), FALSE, 200, 0, 6L, 1L
    ),
    "4 or 8"
  )
})

test_that("patch connectivity reports cell-footprint edge gap and rejects varying dx_row_m", {
  pc <- fastcons:::patch_connectivity_cpp(
    c(1L, 0L, 1L), rep(1, 3L), 1L, 3L, 1000, 1000,
    numeric(), FALSE, 1500, 3, 4L, 1L
  )
  expect_equal(pc$dist_mat[1L, 2L], 1000)
  expect_error(
    fastcons:::patch_connectivity_cpp(
      c(1L, 0L, 1L), rep(1, 3L), 3L, 1L, c(1000, 900, 800), 1000,
      numeric(), FALSE, 2000, 3, 4L, 1L
    ),
    "projected grid"
  )
})

test_that("biodiv_iucn_critb and biodiv_iucn_projected validate domains, thresholds, ConR retirement, seed preservation and 0-row inputs", {
  occ <- data.frame(species = "SpA", lon = c(22.1, 22.2), lat = c(37.1, 37.2))
  expect_error(biodiv_iucn_critb(occ, aoo_km = 0), "aoo_km")
  expect_error(biodiv_iucn_critb(occ, loc_km = -5), "loc_km")
  expect_error(biodiv_iucn_critb(occ, n_aoo_shifts = 0L), "n_aoo_shifts")

  occ5 <- data.frame(species = rep("SpA", 5), lon = c(22.3, 22.35, 22.4, 22.32, 22.38),
                     lat = c(36.9, 36.95, 37.0, 36.98, 36.92))
  expect_error(biodiv_iucn_critb(occ5, method = "ConR"), "retired in fastbiodiv 0.5.0")
  ok5 <- biodiv_iucn_critb(occ5, method = "builtin")
  expect_equal(nrow(ok5), 1L)
  expect_true(ok5$EOO_eff_km2 >= ok5$AOO_km2)

  # C6: preserve caller .Random.seed
  set.seed(9999L)
  invisible(stats::runif(3L))
  seed_before <- get(".Random.seed", envir = .GlobalEnv)
  cb <- biodiv_iucn_critb(occ5, n_aoo_shifts = 10L, seed = 42L)
  expect_equal(nrow(cb), 1L)
  expect_identical(get(".Random.seed", envir = .GlobalEnv), seed_before)

  # 0-row typed output
  occ_empty <- data.frame(species = c("Sp1", NA), lon = c(NA_real_, 22.0), lat = c(37.0, NA_real_))
  cb0 <- biodiv_iucn_critb(occ_empty)
  expect_s3_class(cb0, "data.frame")
  expect_equal(nrow(cb0), 0L)
  expect_true(all(c("species", "EOO_km2", "AOO_km2", "Prelim_Cond_CritB_Cat") %in% names(cb0)))

  df_bad_hi <- data.frame(species = "SpA", PercLoss = 105)
  df_bad_lo <- data.frame(species = "SpA", PercLoss = -5)
  df_bad_inf <- data.frame(species = "SpA", PercLoss = Inf)
  df_ok_na <- data.frame(species = c("SpA", "SpB"), PercLoss = c(50, NA_real_))
  expect_error(biodiv_iucn_projected(df_bad_hi), "0, 100")
  expect_error(biodiv_iucn_projected(df_bad_lo), "0, 100")
  expect_error(biodiv_iucn_projected(df_bad_inf), "Inf")
  expect_error(biodiv_iucn_projected(df_ok_na, thresholds = c(CR = 50, EN = 80, VU = 30, NT = 20)), "strictly ordered")
  expect_error(biodiv_iucn_projected(df_ok_na, thresholds = c(CR = 80, EN = 50, VU = 30)), "CR.*EN.*VU.*NT")
  ok <- biodiv_iucn_projected(df_ok_na)
  expect_identical(ok$projected_category, c("EN", NA_character_))
})

test_that("v0.5.1 C1: non-metre linearUnits scaling in dVoCC/gVoCC and CRS/geometry checks in connectivity", {
  ft_m <- 1200 / 3937
  r_ft <- terra::rast(nrows = 12, ncols = 12, xmin = 0, xmax = 12000, ymin = 0, ymax = 12000, crs = "EPSG:2263")
  xy_ft <- terra::xyFromCell(r_ft, seq_len(terra::ncell(r_ft)))
  terra::values(r_ft) <- 20.0 - 0.5 * (xy_ft[, 2L] * ft_m / 1000.0)
  r_ft_fut <- r_ft + 0.5

  r_m <- terra::rast(nrows = 12, ncols = 12, xmin = 0, xmax = 12000 * ft_m, ymin = 0, ymax = 12000 * ft_m, crs = "EPSG:3035")
  terra::values(r_m) <- terra::values(r_ft, mat = FALSE)
  r_m_fut <- r_m + 0.5

  gv_ft <- biodiv_climate_velocity(r_ft, r_ft_fut, method = "gradient", dt_yr = 50)
  gv_m  <- biodiv_climate_velocity(r_m,  r_m_fut,  method = "gradient", dt_yr = 50)
  expect_equal(
    terra::values(gv_ft$raster[["velocity_km_yr"]], mat = FALSE),
    terra::values(gv_m$raster[["velocity_km_yr"]],  mat = FALSE),
    tolerance = 1e-6
  )

  dv_ft <- biodiv_climate_velocity(r_ft, r_ft_fut, method = "analogue", dt_yr = 50, tol = 0.08)
  dv_m  <- biodiv_climate_velocity(r_m,  r_m_fut,  method = "analogue", dt_yr = 50, tol = 0.08)
  expect_equal(
    terra::values(dv_ft$raster[["dist_km"]], mat = FALSE),
    terra::values(dv_m$raster[["dist_km"]],  mat = FALSE),
    tolerance = 1e-6
  )
  expect_equal(
    terra::values(dv_ft$raster[["velocity_km_yr"]], mat = FALSE),
    terra::values(dv_m$raster[["velocity_km_yr"]],  mat = FALSE),
    tolerance = 1e-6
  )

  r_utm <- terra::rast(nrows = 10, ncols = 10, xmin = 600000, xmax = 610000, ymin = 4100000, ymax = 4110000, crs = "EPSG:32634")
  terra::values(r_utm) <- 1.0
  src_utm <- sf::st_as_sf(data.frame(x = 601500, y = 4105500), coords = c("x", "y"), crs = 32634)
  dst_utm <- sf::st_as_sf(data.frame(x = 608500, y = 4105500), coords = c("x", "y"), crs = 32634)
  src_ll  <- sf::st_transform(src_utm, 4326)
  dst_ll  <- sf::st_transform(dst_utm, 4326)

  c_utm <- biodiv_connectivity(resistance = r_utm, sources = src_utm, targets = dst_utm)
  c_ll  <- biodiv_connectivity(resistance = r_utm, sources = src_ll,  targets = dst_ll)
  expect_equal(c_ll$corridor$lcp_cost, c_utm$corridor$lcp_cost, tolerance = 1e-6)
  expect_identical(c_ll$corridor$lcp_cells, c_utm$corridor$lcp_cells)

  r_bad <- terra::rast(nrows = 10, ncols = 10, xmin = 605000, xmax = 615000, ymin = 4100000, ymax = 4110000, crs = "EPSG:32634")
  terra::values(r_bad) <- 1L
  expect_error(biodiv_connectivity(resistance = r_utm, sources = r_bad), "geometry")
})

test_that("GC-10: biodiv_edge(edge2) and biodiv_prioritize() reject silent NA/category coercions", {
  set.seed(8210L)
  tr <- ape::rtree(12L, tip.label = paste0("S", 1:12))
  tr_unr <- ape::unroot(tr)
  tbl_ok <- data.frame(species = paste0("S", 1:5), category = c("CR", "EN", "VU", "NT", "LC"), stringsAsFactors = FALSE)
  expect_error(biodiv_edge(tr_unr, tbl_ok, method = "edge2", n_pext_draws = 5L), "rooted")

  tbl_messy <- data.frame(species = paste0("S", 1:5), category = c("cr", " en ", "Vu", "nt ", " LC"), stringsAsFactors = FALSE)
  e_clean <- biodiv_edge(tr, tbl_ok,    method = "edge2", n_pext_draws = 10L, seed = 9L)
  e_messy <- biodiv_edge(tr, tbl_messy, method = "edge2", n_pext_draws = 10L, seed = 9L)
  expect_identical(e_messy$species_table$EDGE2, e_clean$species_table$EDGE2)

  tbl_bad <- data.frame(species = paste0("S", 1:3), category = c("CR", "CR(PE)", "LC"), stringsAsFactors = FALSE)
  expect_error(biodiv_edge(tr, tbl_bad, method = "edge2", n_pext_draws = 5L), "Unrecognized IUCN")

  tbl_na <- data.frame(species = paste0("S", 1:4), category = c("CR", NA_character_, "", "LC"), stringsAsFactors = FALSE)
  e_na <- biodiv_edge(tr, tbl_na, method = "edge2", n_pext_draws = 10L, seed = 9L)
  expect_true(all(is.na(e_na$species_table$GE2[2:3])))
  expect_true(all(is.na(e_na$species_table$EDGE2[2:3])))
  expect_true(all(is.finite(e_na$species_table$EDGE2[c(1L, 4L)])))

  pm_partial <- c(S1 = 0.97, S4 = 0.060625)
  e_part <- biodiv_edge(tr, tbl_na, method = "edge2", pext_map = pm_partial)
  expect_true(all(is.na(e_part$species_table$GE2[2:3])))
  expect_true(all(is.na(e_part$species_table$EDGE2[2:3])))

  r <- terra::rast(nrows = 3, ncols = 3, xmin = 0, xmax = 3000, ymin = 0, ymax = 3000, crs = "EPSG:32634")
  stk <- terra::rast(lapply(1:3, function(j) terra::setValues(r, c(1, 1, 0, 1, 0, 1, 0, 1, 1))))
  names(stk) <- paste0("sp", 1:3)
  expect_error(biodiv_prioritize(stk, cell_cost = c(1, NA, rep(1, 7L))), "cell_cost")
  expect_error(biodiv_prioritize(stk, cell_cost = c(0, rep(1, 8L))),     "cell_cost")
  expect_error(biodiv_prioritize(stk, sp_weights = c(1, NA, 1)),         "sp_weights")
  expect_error(biodiv_prioritize(stk, sp_weights = c(1, -1, 1)),         "sp_weights")

  poly_sfc <- sf::st_sfc(sf::st_polygon(list(rbind(c(0, 0), c(1500, 0), c(1500, 1500), c(0, 1500), c(0, 0)))), crs = 32634)
  pr_sfc <- biodiv_prioritize(stk, locked_in = poly_sfc, warp_factor = 1L)
  expect_s3_class(pr_sfc, "biodiv_priority")

  poly_nocrs <- sf::st_sfc(sf::st_polygon(list(rbind(c(0, 0), c(1500, 0), c(1500, 1500), c(0, 1500), c(0, 0)))))
  expect_error(biodiv_prioritize(stk, locked_in = poly_nocrs, warp_factor = 1L), "no CRS")
})
