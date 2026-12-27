# Helper: build exact dense Laplacian & Moore-Penrose pseudoinverse L+ for tiny test grids
dense_laplacian_reff <- function(res_mat, dx_m, dy_m, directions = 8L) {
  H <- nrow(res_mat)
  W <- ncol(res_mat)
  # Row-major cell indexing matching terra
  rv <- as.numeric(t(res_mat))
  act <- which(is.finite(rv) & rv > 0)
  M <- length(act)
  cell_to_m <- rep(NA_integer_, H * W)
  cell_to_m[act] <- seq_len(M)
  L <- matrix(0.0, M, M)

  dr <- if (directions == 4L) c(-1L, 0L, 0L, 1L) else c(-1L, -1L, -1L, 0L, 0L, 1L, 1L, 1L)
  dc <- if (directions == 4L) c(0L, -1L, 1L, 0L) else c(-1L, 0L, 1L, -1L, 1L, -1L, 0L, 1L)

  for (u in seq_len(M)) {
    c0 <- act[u] - 1L
    r <- (c0 %/% W) + 1L
    c <- (c0 %% W) + 1L
    for (k in seq_along(dr)) {
      nr <- r + dr[k]; nc <- c + dc[k]
      if (nr < 1L || nr > H || nc < 1L || nc > W) next
      ncell <- (nr - 1L) * W + nc
      v <- cell_to_m[ncell]
      if (is.na(v)) next
      d_m <- if (nr == r) dx_m else if (nc == c) dy_m else sqrt(dx_m^2 + dy_m^2)
      g <- 2.0 / (d_m * (rv[act[u]] + rv[ncell]))
      L[u, v] <- -g
      L[u, u] <- L[u, u] + g
    }
  }
  eig <- eigen(L, symmetric = TRUE)
  inv_vals <- ifelse(eig$values > 1e-12 * max(eig$values), 1.0 / eig$values, 0.0)
  L_pinv <- eig$vectors %*% (inv_vals * t(eig$vectors))
  list(L = L, L_pinv = L_pinv, cell_to_m = cell_to_m)
}

test_that("biodiv_suitability_to_resistance enforces G8 guards, expm1 accuracy & hard-over-soft barriers", {
  r01 <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5000, ymin = 0, ymax = 5000, crs = "EPSG:3035")
  vals <- seq(0, 1, length.out = 25)
  vals[1] <- NA_real_
  terra::values(r01) <- vals

  # Rejects unscaled [0, 1000] when scale = 1; succeeds when scale = 1000
  r1000 <- r01 * 1000
  expect_error(biodiv_suitability_to_resistance(r1000), "outside \\[0, scale\\]")
  res01   <- biodiv_suitability_to_resistance(r01,   method = "keeley", c = 8, min_res = 1, max_res = 100, scale = 1)
  res1000 <- biodiv_suitability_to_resistance(r1000, method = "keeley", c = 8, min_res = 1, max_res = 100, scale = 1000)
  expect_equal(as.numeric(terra::values(res01, mat = FALSE)),
               as.numeric(terra::values(res1000, mat = FALSE)), tolerance = 1e-12)
  expect_true(is.na(as.numeric(terra::values(res01, mat = FALSE))[1]))

  # Analytical Keeley accuracy down to |c| = 1e-10 (exact linear limit, zero cancellation)
  res_tiny <- biodiv_suitability_to_resistance(r01, method = "keeley", c = 1e-10, min_res = 1, max_res = 100)
  res_lin  <- biodiv_suitability_to_resistance(r01, method = "linear", min_res = 1, max_res = 100)
  expect_equal(as.numeric(terra::values(res_tiny, mat = FALSE)),
               as.numeric(terra::values(res_lin, mat = FALSE)), tolerance = 1e-12)

  # Validation of 0 < min_res < max_res
  expect_error(biodiv_suitability_to_resistance(r01, min_res = 0, max_res = 100), "min_res")
  expect_error(biodiv_suitability_to_resistance(r01, min_res = 50, max_res = 50), "max_res")

  # Hard NA barrier overrides soft finite barrier regardless of list order!
  b_hard <- terra::rast(r01); terra::values(b_hard) <- 0; b_hard[12] <- 1; b_hard[13] <- 1
  b_soft <- terra::rast(r01); terra::values(b_soft) <- 0; b_soft[13] <- 1; b_soft[14] <- 1
  res_bar <- biodiv_suitability_to_resistance(
    r01, method = "keeley", c = 8, min_res = 1, max_res = 100,
    barriers = list(b_hard, b_soft), barrier_resistance = c(NA_real_, 500)
  )
  bv <- as.numeric(terra::values(res_bar, mat = FALSE))
  expect_true(is.na(bv[1]))    # NA suitability stays NA
  expect_true(is.na(bv[12]))   # hard barrier -> NA
  expect_true(is.na(bv[13]))   # overlap hard + soft -> hard NA wins!
  expect_equal(bv[14], 500)    # soft-only barrier -> 500
  expect_identical(attr(res_bar, "esmverse_meta")$function_name, "biodiv_suitability_to_resistance")
})

test_that("biodiv_connectivity method='circuit' matches dense L+ pseudoinverse, Kirchhoff & 1T==2T==4T", {
  # 6x6 heterogeneous grid with resistance 1..100 + soft barrier 500 + NA obstacle
  set.seed(42)
  res_mat <- matrix(round(runif(36, 1, 100), 2), nrow = 6, ncol = 6)
  res_mat[3, 3] <- NA_real_
  res_mat[3, 4] <- 500.0
  r_res <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 6000, ymin = 0, ymax = 6000, crs = "EPSG:3035")
  terra::values(r_res) <- as.numeric(t(res_mat))

  # Positional safety check: method is strictly after n_threads
  fm <- names(formals(biodiv_connectivity))
  expect_equal(match("method", fm), match("n_threads", fm) + 1L)

  src_cells <- c(1L, 6L, 31L, 36L)
  for (dirs in c(4L, 8L)) {
    ref <- dense_laplacian_reff(res_mat, dx_m = 1000, dy_m = 1000, directions = dirs)
    res_c <- biodiv_connectivity(resistance = r_res, sources = src_cells,
                                 directions = dirs, n_threads = 1L,
                                 method = "circuit", tol = 1e-10, max_iter = 20000L)
    expect_s3_class(res_c, "biodiv_connectivity")
    expect_true(res_c$circuit$all_converged)
    expect_lte(res_c$circuit$max_kirchhoff_residual, 1e-10)
    expect_identical(attr(res_c, "esmverse_meta")$function_name, "biodiv_connectivity")
    expect_true(inherits(res_c$resistance, "SpatRaster"))

    # Exact dense L+ comparison for every pair
    R_got <- res_c$circuit$effective_resistance
    for (i in seq_along(src_cells)) {
      for (j in seq_along(src_cells)) {
        ui <- ref$cell_to_m[src_cells[i]]
        uj <- ref$cell_to_m[src_cells[j]]
        r_true <- ref$L_pinv[ui, ui] + ref$L_pinv[uj, uj] - 2 * ref$L_pinv[ui, uj]
        expect_equal(R_got[i, j], r_true, tolerance = 1e-6)
      }
    }
  }

  # NA barrier source errors loudly (G2)
  na_cell <- terra::cellFromRowCol(r_res, 3, 3)
  expect_error(
    biodiv_connectivity(resistance = r_res, sources = c(1L, na_cell), method = "circuit"),
    "NA or impassable barrier"
  )

  # Disconnected barrier returns exact Inf effective resistance (G2)
  res_split <- res_mat
  res_split[, 3] <- NA_real_
  r_split <- terra::rast(r_res); terra::values(r_split) <- as.numeric(t(res_split))
  c_split <- biodiv_connectivity(resistance = r_split, sources = c(1L, 6L), method = "circuit")
  expect_equal(c_split$circuit$n_components, 2L)
  expect_true(is.infinite(c_split$circuit$effective_resistance[1, 2]))
  expect_false(c_split$circuit$diagnostics$same_component[1])

  # 1T == 2T (and 4T off-CRAN) IEEE-754 bit-identity on 50x50 grid (n = 2500 >= 2048 OpenMP threshold!)
  set.seed(123)
  r_big <- terra::rast(nrows = 50, ncols = 50, xmin = 0, xmax = 50000, ymin = 0, ymax = 50000, crs = "EPSG:3035")
  terra::values(r_big) <- runif(2500, 1, 50)
  c1 <- biodiv_connectivity(resistance = r_big, sources = c(1L, 2500L), targets = c(50L, 2451L),
                            method = "circuit", tol = 1e-8, n_threads = 1L)
  c2 <- biodiv_connectivity(resistance = r_big, sources = c(1L, 2500L), targets = c(50L, 2451L),
                            method = "circuit", tol = 1e-8, n_threads = 2L)
  expect_identical(c1$circuit$effective_resistance, c2$circuit$effective_resistance)
  expect_identical(as.numeric(terra::values(c1$current, mat = FALSE)),
                   as.numeric(terra::values(c2$current, mat = FALSE)))
  if (identical(Sys.getenv("NOT_CRAN"), "true")) {
    c4 <- biodiv_connectivity(resistance = r_big, sources = c(1L, 2500L), targets = c(50L, 2451L),
                              method = "circuit", tol = 1e-8, n_threads = 4L)
    expect_identical(c1$circuit$effective_resistance, c4$circuit$effective_resistance)
    expect_identical(as.numeric(terra::values(c1$current, mat = FALSE)),
                     as.numeric(terra::values(c4$current, mat = FALSE)))
  }
})

test_that("biodiv_connectivity method='omniscape' enforces target-grounded polarity, odd block_size, norm_current & 1T==2T==4T", {
  # 1. Even block_size rejected loudly (G7)
  r_unif <- terra::rast(nrows = 12, ncols = 12, xmin = 0, xmax = 12000, ymin = 0, ymax = 12000, crs = "EPSG:3035")
  terra::values(r_unif) <- 2.0
  expect_error(
    biodiv_connectivity(resistance = r_unif, method = "omniscape", radius_cells = 3L, block_size = 2L),
    "odd integer"
  )

  # 2. Exact analytical Omniscape.jl polarity verification on 1x3 chain A -- B -- C
  #    w_A = 1, w_B = 5, w_C = 1; R = 1 everywhere; radius_cells = 3, block_size = 1
  #    Solve target A (w_t = 1): sources B (5), C (1), sum = 6 -> I_B = 5/6, I_C = 1/6, sink A = -1
  #      Branch currents: |I_CB| = 1/6, |I_BA| = 1
  #      Node currents: A = 0.5*(1 + 1) = 1; B = 0.5*(1/6 + 1 + 5/6) = 1; C = 0.5*(1/6 + 1/6) = 1/6
  #    Solve target B (w_t = 5): sources A (1), C (1), sum = 2 -> I_A = 2.5, I_C = 2.5, sink B = -5
  #      Branch currents: |I_AB| = 2.5, |I_CB| = 2.5
  #      Node currents: A = 2.5, B = 5.0, C = 2.5
  #    Solve target C (w_t = 1): symmetric to A -> A = 1/6, B = 1, C = 1
  #    TOTAL: A = 1 + 2.5 + 1/6 = 22/6 = 11/3; B = 1 + 5 + 1 = 7; C = 11/3!
  r_1x3 <- terra::rast(nrows = 1, ncols = 3, xmin = 0, xmax = 3000, ymin = 0, ymax = 1000, crs = "EPSG:3035")
  terra::values(r_1x3) <- c(1, 1, 1)
  r_src <- terra::rast(r_1x3); terra::values(r_src) <- c(1, 5, 1)

  om_pol <- biodiv_connectivity(resistance = r_1x3, method = "omniscape",
                                radius_cells = 3L, block_size = 1L,
                                source_strength = r_src, source_threshold = 0,
                                tol = 1e-10, compute_null = TRUE)
  expect_true(om_pol$circuit$all_converged)
  expect_identical(om_pol$circuit$polarity, "target_grounded_sources_injected")
  curr_v <- as.numeric(terra::values(om_pol$current[["current"]], mat = FALSE))
  expect_equal(curr_v, c(11 / 3, 7.0, 11 / 3), tolerance = 1e-8)
  # Uniform resistance == null -> norm_current == 1 everywhere
  nc_v <- as.numeric(terra::values(om_pol$current[["norm_current"]], mat = FALSE))
  expect_equal(nc_v, c(1, 1, 1), tolerance = 1e-8)

  # 3. Heterogeneous landscape with compute_null = TRUE & 1T == 2T == 4T bit-identity
  set.seed(77)
  r_het <- terra::rast(nrows = 15, ncols = 15, xmin = 0, xmax = 15000, ymin = 0, ymax = 15000, crs = "EPSG:3035")
  rv_h <- runif(225, 1, 20)
  rv_h[c(50, 51, 52)] <- NA_real_
  terra::values(r_het) <- rv_h

  o1 <- biodiv_connectivity(resistance = r_het, method = "omniscape",
                            radius_cells = 4L, block_size = 3L,
                            compute_null = TRUE, tol = 1e-8, n_threads = 1L)
  o2 <- biodiv_connectivity(resistance = r_het, method = "omniscape",
                            radius_cells = 4L, block_size = 3L,
                            compute_null = TRUE, tol = 1e-8, n_threads = 2L)
  expect_identical(names(o1$current), c("current", "flow_potential", "norm_current"))
  expect_true(o1$circuit$all_converged)
  expect_identical(terra::values(o1$current, mat = TRUE), terra::values(o2$current, mat = TRUE))
  if (identical(Sys.getenv("NOT_CRAN"), "true")) {
    o4 <- biodiv_connectivity(resistance = r_het, method = "omniscape",
                              radius_cells = 4L, block_size = 3L,
                              compute_null = TRUE, tol = 1e-8, n_threads = 4L)
    expect_identical(terra::values(o1$current, mat = TRUE), terra::values(o4$current, mat = TRUE))
  }

  # Verify norm_current == current / flow_potential
  m_vals <- terra::values(o1$current, mat = TRUE)
  ok_fp <- is.finite(m_vals[, "flow_potential"]) & m_vals[, "flow_potential"] > 0
  expect_equal(m_vals[ok_fp, "norm_current"],
               m_vals[ok_fp, "current"] / m_vals[ok_fp, "flow_potential"], tolerance = 1e-12)

  # max_solves safety guard
  expect_error(
    biodiv_connectivity(resistance = r_het, method = "omniscape",
                        radius_cells = 4L, block_size = 1L, max_solves = 10L),
    "exceeding `max_solves`"
  )
})
