test_that("biodiv_edge(edge2) rejects/warns on unmatched pext_map keys instead of silent all-NA", {
  set.seed(2201L)
  tr <- ape::rtree(8L, tip.label = paste0("S", 1:8))
  tbl <- data.frame(
    species = paste0("S", 1:4),
    category = c("CR", "EN", "VU", "LC"),
    stringsAsFactors = FALSE
  )

  # 1. Completely unmatched species map must fail loudly (not silently return all NA)
  expect_error(
    biodiv_edge(tr, tbl, method = "edge2", pext_map = c(WrongSp1 = 0.5, WrongSp2 = 0.2)),
    "None of the names in `pext_map` match"
  )

  # 2. Partially matched species map warns explicitly on unmatched names while scoring matched ones
  expect_warning(
    res_part <- biodiv_edge(tr, tbl, method = "edge2", pext_map = c(S1 = 0.9, TypoSp = 0.4)),
    "absent from `full_tree\\$tip.label`"
  )
  expect_true(is.finite(res_part$species_table$EDGE2[1L]))
  expect_true(is.na(res_part$species_table$EDGE2[2L]))

  # 3. Category map that matches valid IUCN codes but zero focal rows warns explicitly
  tbl_cr <- data.frame(species = c("S1", "S2"), category = c("CR", "CR"), stringsAsFactors = FALSE)
  expect_warning(
    res_none <- biodiv_edge(tr, tbl_cr, method = "edge2", pext_map = c(LC = 0.060625)),
    "None of the focal species"
  )
  expect_true(all(is.na(res_none$species_table$EDGE2)))
})

test_that("biodiv_iucn_critb uses isotropic local equal-area AOO grid and compliant IUCN v16 NT string", {
  # 1. High-latitude (65 N) isotropy test:
  #    - 1.4 km N-S pair MUST fit in 1 AOO cell (4 km^2) under shifts (buggy CEA stretched to 3.31 km -> 8 km^2!)
  #    - 2.6 km E-W pair CANNOT fit in 1 AOO cell (must be 8 km^2; buggy CEA compressed to 1.10 km -> 4 km^2!)
  lat0 <- 65.0
  dlat_1p4km <- 1.4 / 111.32
  dlon_2p6km <- 2.6 / (111.32 * cos(lat0 * pi / 180.0))

  occ_iso <- rbind(
    data.frame(species = "NS_1p4km", lon = c(20.0, 20.0), lat = c(lat0, lat0 + dlat_1p4km)),
    data.frame(species = "EW_2p6km", lon = c(20.0, 20.0 + dlon_2p6km), lat = c(lat0, lat0))
  )
  res_iso <- biodiv_iucn_critb(occ_iso, aoo_km = 2, n_aoo_shifts = 25L, seed = 42L)
  ns_row <- res_iso[res_iso$species == "NS_1p4km", ]
  ew_row <- res_iso[res_iso$species == "EW_2p6km", ]
  expect_equal(ns_row$AOO_km2, 4.0)
  expect_equal(ew_row$AOO_km2, 8.0)

  # 2. Compliant IUCN Red List Guidelines v16 NT formatting:
  #    Place 12 well-separated points spanning a ~155 km x 155 km square (~24,000 km^2 EOO, 12 locations)
  #    => 20000 <= EOO_eff < 30000 and 11 <= Locations <= 15 => Cat = "NT", Code = "NT" (NEVER "NT B1ab(iii)")!
  xs <- c(0, 50, 100, 155, 155, 155, 155, 100, 50, 0, 0, 0) / (111.32 * cos(38.0 * pi / 180.0))
  ys <- c(0, 0, 0, 0, 50, 100, 155, 155, 155, 155, 100, 50) / 111.32
  occ_nt <- data.frame(species = "NT_Test", lon = 22.0 + xs, lat = 38.0 + ys)
  res_nt <- biodiv_iucn_critb(occ_nt, aoo_km = 2, loc_km = 10, n_aoo_shifts = 5L, decline = "Decreasing", seed = 1L)
  expect_gt(res_nt$EOO_eff_km2, 20000)
  expect_lt(res_nt$EOO_eff_km2, 30000)
  expect_gt(res_nt$Locations_Proxy, 10L)
  expect_lte(res_nt$Locations_Proxy, 15L)
  expect_identical(res_nt$Prelim_Cond_CritB_Cat, "NT")
  expect_identical(res_nt$Prelim_Cond_CritB_Code, "NT")
})

test_that("biodiv_circuit guards soft-barrier overflow (never R_eff = 0) and double-scaled Kirchhoff tol", {
  # 1. Soft barrier R = 1e308 separating source (cell 1) and target (cell 9) on 3x3 grid:
  #    Edge conductance underflows cleanly -> disconnected component -> R_eff == Inf (NEVER 0.0!)
  r_bar <- terra::rast(nrows = 3L, ncols = 3L, xmin = 0, xmax = 3000, ymin = 0, ymax = 3000, crs = "EPSG:3035")
  terra::values(r_bar) <- c(
    1.0, 1e308, 1.0,
    1.0, 1e308, 1.0,
    1.0, 1e308, 1.0
  )
  c_bar <- biodiv_connectivity(resistance = r_bar, sources = c(1L, 9L),
                               directions = 4L, method = "circuit", tol = 1e-8)
  expect_true(is.infinite(c_bar$circuit$effective_resistance[1L, 2L]))
  expect_gt(c_bar$circuit$effective_resistance[1L, 2L], 0)
  expect_false(c_bar$circuit$diagnostics$same_component[1L])

  # 2. Extreme high uniform resistance (R = 1e200) on 1x3 series resistor chain (1000 m steps):
  #    Exact series R_eff = 2 * (1000 * 1e200) = 2e203! Power-of-2 scaling solves cleanly (NEVER 0 or NaN!)
  r_hi <- terra::rast(nrows = 1L, ncols = 3L, xmin = 0, xmax = 3000, ymin = 0, ymax = 1000, crs = "EPSG:3035")
  terra::values(r_hi) <- c(1e200, 1e200, 1e200)
  c_hi <- biodiv_connectivity(resistance = r_hi, sources = c(1L, 3L),
                              directions = 4L, method = "circuit", tol = 1e-10)
  expect_true(c_hi$circuit$all_converged)
  expect_lte(c_hi$circuit$max_kirchhoff_residual, 1e-10)
  expect_equal(c_hi$circuit$effective_resistance[1L, 2L] / 2e203, 1.0, tolerance = 1e-8)

  # 3. Huge source current (1e14) in Omniscape: Kirchhoff residual must STILL strictly satisfy <= tol
  #    (previously 10 * eps * 1e14 ~ 0.22 falsely accepted unconverged solves!)
  r_om <- terra::rast(nrows = 5L, ncols = 5L, xmin = 0, xmax = 5000, ymin = 0, ymax = 5000, crs = "EPSG:3035")
  terra::values(r_om) <- seq(1, 25)
  r_src <- terra::rast(r_om)
  terra::values(r_src) <- rep(1e14, 25L)
  om_hi <- biodiv_connectivity(resistance = r_om, method = "omniscape",
                               radius_cells = 2L, block_size = 3L,
                               source_strength = r_src, tol = 1e-10, max_iter = 2000L)
  expect_true(om_hi$circuit$all_converged)
  expect_lte(om_hi$circuit$max_kirchhoff_residual, 1e-10)

  # 4. GBC-F01: extreme soft-barrier contrast (1e15) triggers non-convergence warning
  #    without altering numeric return values (and Omniscape warns when any window fails to converge)
  r_1e15 <- terra::rast(nrows = 8L, ncols = 8L, xmin = 0, xmax = 8000, ymin = 0, ymax = 8000, crs = "EPSG:3035")
  xy_1e15 <- terra::crds(r_1e15)
  v_1e15 <- rep(1.0, 64L)
  v_1e15[xy_1e15[, 1L] > 4000 & xy_1e15[, 1L] < 5000] <- 1e15
  terra::values(r_1e15) <- v_1e15
  expect_warning(
    c_1e15 <- biodiv_connectivity(resistance = r_1e15, sources = c(1L, 64L), method = "circuit",
                                circuit_solver = "pairwise_jacobi"),
    "did not converge.*1e9"
  )
  expect_false(c_1e15$circuit$all_converged)
  expect_false(c_1e15$circuit$diagnostics$converged[1L])
  expect_true(is.finite(c_1e15$circuit$effective_resistance[1L, 2L]) &&
              c_1e15$circuit$effective_resistance[1L, 2L] > 0)

  expect_warning(
    om_nc <- biodiv_connectivity(resistance = r_om, method = "omniscape",
                                 radius_cells = 2L, block_size = 3L,
                                 tol = 1e-12, max_iter = 1L),
    "did not converge.*1e9"
  )
  expect_false(om_nc$circuit$all_converged)
})

test_that("fastcons_has_openmp export and .fc_resolve_threads CRAN core capping", {
  omp <- fastcons_has_openmp()
  expect_true(is.logical(omp) && length(omp) == 1L && !is.na(omp))

  old_lim <- Sys.getenv("_R_CHECK_LIMIT_CORES_", unset = NA_character_)
  old_nc  <- Sys.getenv("NOT_CRAN", unset = NA_character_)
  on.exit({
    if (is.na(old_lim)) Sys.unsetenv("_R_CHECK_LIMIT_CORES_") else Sys.setenv("_R_CHECK_LIMIT_CORES_" = old_lim)
    if (is.na(old_nc))  Sys.unsetenv("NOT_CRAN") else Sys.setenv("NOT_CRAN" = old_nc)
  }, add = TRUE)

  Sys.setenv("_R_CHECK_LIMIT_CORES_" = "TRUE")
  Sys.unsetenv("NOT_CRAN")
  expect_identical(fastcons:::.fc_resolve_threads(8L), 2L)
  expect_identical(fastcons:::.fc_resolve_threads(1L), 1L)
  Sys.setenv("NOT_CRAN" = "true")
  expect_identical(fastcons:::.fc_resolve_threads(8L), 8L)
})
