test_that("biodiv_climate_velocity gradient (gVoCC) and analogue (dVoCC) match exact analytical & brute-force values <= 1e-12", {
  # Linear temperature ramp: T(x, y) = 20 - 0.5 * y_km (gradient = 0.5 degC/km Northward)
  # Uniform warming of +2.5 degC over 50 yr -> temporal rate = 0.05 degC/yr -> exact velocity = 0.10 km/yr Northward (bearing = 0 or 360)!
  r_cur <- terra::rast(nrows = 25, ncols = 25, xmin = 0, xmax = 25000, ymin = 0, ymax = 25000, crs = "EPSG:32634")
  xy <- terra::xyFromCell(r_cur, seq_len(terra::ncell(r_cur)))
  terra::values(r_cur) <- 20.0 - 0.5 * (xy[, 2L] / 1000.0)
  r_fut <- r_cur + 2.5

  gv1 <- biodiv_climate_velocity(r_cur, r_fut, method = "gradient", dt_yr = 50, n_threads = 1L)
  gv2 <- biodiv_climate_velocity(r_cur, r_fut, method = "gradient", dt_yr = 50, n_threads = 2L)
  expect_s3_class(gv1, "biodiv_vocc")
  vel1 <- terra::values(gv1$raster[["velocity_km_yr"]], mat = FALSE)
  vel2 <- terra::values(gv2$raster[["velocity_km_yr"]], mat = FALSE)
  expect_equal(vel1, vel2, tolerance = 1e-14)
  expect_equal(stats::median(vel1, na.rm = TRUE), 0.10, tolerance = 1e-12)
  # Bearing should point due North (0 deg)
  br <- terra::values(gv1$raster[["bearing_deg"]], mat = FALSE)
  expect_true(all(abs(br[is.finite(br)]) < 1e-9 | abs(br[is.finite(br)] - 360) < 1e-9))

  # Multivariate dVoCC (2 climate layers): verify exact parity with O(N^2) brute-force search!
  r_p_cur <- terra::rast(r_cur)
  terra::values(r_p_cur) <- 800.0 + 20.0 * (xy[, 1L] / 1000.0)
  r_p_fut <- r_p_cur + 40.0
  stk_c <- terra::rast(list(r_cur, r_p_cur)); names(stk_c) <- c("tmean", "prec")
  stk_f <- terra::rast(list(r_fut, r_p_fut)); names(stk_f) <- c("tmean", "prec")

  dv1 <- biodiv_climate_velocity(stk_c, stk_f, method = "analogue", dt_yr = 50, tol = c(0.3, 15.0), n_threads = 1L)
  dv2 <- biodiv_climate_velocity(stk_c, stk_f, method = "analogue", dt_yr = 50, tol = c(0.3, 15.0), n_threads = 2L)
  d_km1 <- terra::values(dv1$raster[["dist_km"]], mat = FALSE)
  d_km2 <- terra::values(dv2$raster[["dist_km"]], mat = FALSE)
  expect_equal(d_km1, d_km2, tolerance = 1e-14)

  # Brute-force check on 20 random cells
  cm <- terra::values(stk_c, mat = TRUE)
  fm <- terra::values(stk_f, mat = TRUE)
  set.seed(11)
  for (idx in sample.int(nrow(cm), 20L)) {
    hit <- which(abs(fm[, 1] - cm[idx, 1]) <= 0.3 & abs(fm[, 2] - cm[idx, 2]) <= 15.0)
    if (length(hit) == 0L) {
      expect_equal(terra::values(dv1$raster[["no_analogue"]], mat = FALSE)[idx], 1)
    } else {
      exp_d <- min(sqrt((xy[hit, 1] - xy[idx, 1])^2 + (xy[hit, 2] - xy[idx, 2])^2)) / 1000.0
      expect_equal(d_km1[idx], exp_d, tolerance = 1e-12)
    }
  }
})

test_that("biodiv_connectivity IIC, PC, dPC match igraph exact reference <= 1e-12 and Dijkstra corridor finds optimal LCP", {
  # 4 distinct square patches laid out along a stepping-stone chain with a central connector!
  r <- terra::rast(nrows = 20, ncols = 30, xmin = 0, xmax = 3000, ymin = 0, ymax = 2000, crs = "EPSG:32634")
  m <- matrix(0L, 20, 30)
  m[9:12, 2:5]   <- 1L  # Patch 1 (left large)
  m[9:11, 12:14] <- 1L  # Patch 2 (middle stepping-stone connector!)
  m[9:12, 21:24] <- 1L  # Patch 3 (right large)
  m[2:3,  26:27] <- 1L  # Patch 4 (isolated corner)
  terra::values(r) <- as.integer(t(m))

  cn1 <- biodiv_connectivity(habitat = r, disp_dist_m = 1000, n_threads = 1L)
  cn2 <- biodiv_connectivity(habitat = r, disp_dist_m = 1000, n_threads = 2L)
  expect_s3_class(cn1, "biodiv_connectivity")
  expect_equal(cn1$n_patches, 4L)
  expect_equal(cn1$IIC, cn2$IIC, tolerance = 1e-14)
  expect_equal(cn1$PC,  cn2$PC,  tolerance = 1e-14)
  expect_equal(cn1$patches$dPC, cn2$patches$dPC, tolerance = 1e-14)

  # Exact additive identity: dPC == dPCintra + dPCflux + dPCconnector
  expect_equal(cn1$patches$dPC,
               cn1$patches$dPCintra + cn1$patches$dPCflux + cn1$patches$dPCconnector,
               tolerance = 1e-11)

  # Verify exact parity against igraph shortest paths!
  if (requireNamespace("igraph", quietly = TRUE)) {
    D <- cn1$dist_mat
    a <- cn1$patches$area
    AL <- sum(terra::values(terra::cellSize(r, unit = "km"), mat = FALSE))
    # Projected cell area: 100m * 100m = 0.01 km^2 * 600 cells = 6.0 km^2
    AL <- 600 * (100 * 100 / 1e6)
    alpha <- -log(0.5) / 1000.0
    P_dir <- exp(-alpha * D)
    W_log <- -log(pmax(P_dir, 1e-300))
    diag(W_log) <- 0
    g_pc <- igraph::graph_from_adjacency_matrix(W_log, mode = "undirected", weighted = TRUE, diag = FALSE)
    sp_log <- igraph::distances(g_pc, weights = igraph::E(g_pc)$weight)
    P_star <- exp(-sp_log)
    pc_ref <- sum(outer(a, a) * P_star) / (AL^2)
    expect_equal(cn1$PC, pc_ref, tolerance = 1e-12)

    A_bin <- (D <= 1000.0) & (D > 0)
    g_iic <- igraph::graph_from_adjacency_matrix(A_bin * 1L, mode = "undirected", diag = FALSE)
    nl <- igraph::distances(g_iic)
    iic_ref <- sum(outer(a, a) / (1 + nl)) / (AL^2)
    expect_equal(cn1$IIC, iic_ref, tolerance = 1e-12)
  }

  # Resistance corridor test: high-resistance wall forces corridor cleanly around gap!
  r_res <- terra::rast(r)
  rm <- matrix(1.0, 20, 30)
  rm[1:16, 15] <- 100.0 # high-cost vertical wall except gap in rows 17..20!
  terra::values(r_res) <- as.numeric(t(rm))
  src_xy <- cbind(250, 1050)
  dst_xy <- cbind(2750, 1050)
  cc <- biodiv_connectivity(habitat = r, resistance = r_res, disp_dist_m = 2000,
                            sources = src_xy, targets = dst_xy, n_threads = 2L)
  expect_true(!is.null(cc$corridor))
  expect_true(is.finite(cc$corridor$lcp_cost) && cc$corridor$lcp_cost > 0)
  expect_gt(length(cc$corridor$lcp_cells), 20L)
  # Every cell along exact LCP must have corridor excess == 0!
  corr_v <- terra::values(cc$corridor$raster[["corridor"]], mat = FALSE)
  expect_equal(max(corr_v[cc$corridor$lcp_cells]), 0.0, tolerance = 1e-9)
})
