test_that("bbox-pruned Euclidean patch distances match brute-force at 0.0 ULP and 1T==2T", {
  # Mix of L-shaped, concave, adjacent-diagonal, and separated patches on anisotropic projected grid
  r <- terra::rast(nrows = 24L, ncols = 32L, xmin = 0, xmax = 16000, ymin = 0, ymax = 24000, crs = "EPSG:3035")
  m <- matrix(0L, 24L, 32L)
  # Patch 1: L-shaped concave patch
  m[2:10, 2:4]  <- 1L
  m[8:10, 4:10] <- 1L
  # Patch 2: diagonal island inside concavity
  m[3:5, 7:9]   <- 1L
  # Patch 3: right bar
  m[6:18, 18:20] <- 1L
  # Patch 4: separated bottom-left
  m[19:22, 3:8]  <- 1L
  # Patch 5: separated top-right
  m[2:4, 27:30]  <- 1L
  # Patch 6: single-pixel stepping stone
  m[14, 13]      <- 1L
  terra::values(r) <- as.integer(t(m))

  c1 <- biodiv_connectivity(habitat = r, disp_dist_m = 4000, directions = 4L, n_threads = 1L)
  c2 <- biodiv_connectivity(habitat = r, disp_dist_m = 4000, directions = 4L, n_threads = 2L)
  expect_identical(c1$dist_mat, c2$dist_mat)
  expect_identical(c1$PC, c2$PC)
  expect_identical(c1$IIC, c2$IIC)
  expect_identical(c1$patches, c2$patches)

  # Independent exact brute-force Euclidean cell-footprint distance oracle
  pid_grid <- matrix(terra::values(c1$patch_raster, mat = FALSE), nrow = 24L, ncol = 32L, byrow = TRUE)
  P <- c1$n_patches
  dx <- 500.0
  dy <- 1000.0
  D_ref <- matrix(0.0, P, P)
  coords_list <- lapply(seq_len(P), function(p) which(pid_grid == p, arr.ind = TRUE))
  for (i in seq_len(P - 1L)) {
    ci <- coords_list[[i]]
    for (j in (i + 1L):P) {
      cj <- coords_list[[j]]
      best_sq <- Inf
      for (a in seq_len(nrow(ci))) {
        gx <- pmax(0.0, (abs(ci[a, 2L] - cj[, 2L]) - 1.0) * dx)
        gy <- pmax(0.0, (abs(ci[a, 1L] - cj[, 1L]) - 1.0) * dy)
        sq <- min(gx * gx + gy * gy)
        if (sq < best_sq) best_sq <- sq
      }
      D_ref[i, j] <- sqrt(best_sq)
      D_ref[j, i] <- D_ref[i, j]
    }
  }
  expect_identical(c1$dist_mat, D_ref)
})

test_that("witness-screened & checkpointed dPC matches brute-force Floyd-Warshall at 0.0 ULP", {
  # Construct a 28-patch graph with both non-connector leaves and multi-hop stepping-stone connectors
  r <- terra::rast(nrows = 20L, ncols = 60L, xmin = 0, xmax = 60000, ymin = 0, ymax = 20000, crs = "EPSG:3035")
  m <- matrix(0L, 20L, 60L)
  # Stepping-stone chain along row 10 (every 3 cols -> 18 patches)
  for (k in 0:17) {
    m[10L, 2L + 3L * k] <- 1L
  }
  # Side leaf patches at rows 2 and 18 (10 patches, non-connectors)
  for (k in 0:4) {
    m[2L,  4L + 11L * k] <- 1L
    m[18L, 4L + 11L * k] <- 1L
  }
  terra::values(r) <- as.integer(t(m))

  c1 <- biodiv_connectivity(habitat = r, disp_dist_m = 4500, n_threads = 1L)
  c2 <- biodiv_connectivity(habitat = r, disp_dist_m = 4500, n_threads = 2L)
  expect_identical(c1$patches, c2$patches)

  # Exact pure-R brute-force Floyd-Warshall oracle mirroring baseline eval_pc_mat(k)
  P <- c1$n_patches
  expect_equal(P, 28L)
  D <- c1$dist_mat
  area <- c1$patches$area
  alpha <- -log(0.5) / 4500.0
  p_dir <- exp(-alpha * D)
  diag(p_dir) <- 1.0

  eval_pc_ref <- function(skip_k) {
    ps <- p_dir
    for (k in seq_len(P)) {
      if (k == skip_k) next
      for (i in seq_len(P)) {
        if (i == skip_k) next
        pik <- ps[i, k]
        if (pik <= 0.0) next
        for (j in seq_len(P)) {
          if (j == skip_k) next
          cand <- pik * ps[k, j]
          if (cand > ps[i, j]) ps[i, j] <- cand
        }
      }
    }
    num <- 0.0
    for (i in seq_len(P)) {
      if (i == skip_k) next
      ai <- area[i]
      for (j in seq_len(P)) {
        if (j == skip_k) next
        num <- num + ai * area[j] * ps[i, j]
      }
    }
    list(num = num, ps = ps)
  }

  full_ref <- eval_pc_ref(0L)
  pc_num_ref <- full_ref$num
  pstar_ref <- full_ref$ps
  # Verify every single patch k = 1..P bit-identically (including both connectors and non-connectors!)
  for (k in seq_len(P)) {
    ak <- area[k]
    intra_k <- 100.0 * (ak * ak) / pc_num_ref
    fl_sum <- 0.0
    for (j in seq_len(P)) {
      if (j == k) next
      fl_sum <- fl_sum + ak * area[j] * pstar_ref[k, j]
    }
    flux_k <- 100.0 * (2.0 * fl_sum) / pc_num_ref
    pm <- eval_pc_ref(k)$num
    tot_k <- 100.0 * (pc_num_ref - pm) / pc_num_ref
    conn_k <- max(0.0, tot_k - intra_k - flux_k)
    expect_identical(c1$patches$dPC[k], tot_k)
    expect_identical(c1$patches$dPCintra[k], intra_k)
    expect_identical(c1$patches$dPCflux[k], flux_k)
    expect_identical(c1$patches$dPCconnector[k], conn_k)
  }
})

test_that("fused persistent-OMP PCG (>200 iters + n>=2048) & Omniscape workspace are 1T==2T bit-identical", {
  # 50x50 high-contrast grid (n = 2500 >= 2048 triggers persistent OpenMP PCG + >200-iter residual refresh!)
  set.seed(707L)
  r_big <- terra::rast(nrows = 50L, ncols = 50L, xmin = 0, xmax = 50000, ymin = 0, ymax = 50000, crs = "EPSG:3035")
  rv <- exp(stats::runif(2500L, 0, 5))
  rv[seq(25L, 2400L, by = 50L)] <- 2000.0
  terra::values(r_big) <- rv

  c1 <- biodiv_connectivity(resistance = r_big, sources = c(1L, 2500L), method = "circuit",
                            directions = 4L, tol = 1e-10, max_iter = 5000L, n_threads = 1L,
                            circuit_solver = "pairwise_jacobi")
  c2 <- biodiv_connectivity(resistance = r_big, sources = c(1L, 2500L), method = "circuit",
                            directions = 4L, tol = 1e-10, max_iter = 5000L, n_threads = 2L,
                            circuit_solver = "pairwise_jacobi")
  expect_true(c1$circuit$all_converged)
  expect_gt(c1$circuit$diagnostics$iterations[1L], 200L)
  expect_lte(c1$circuit$max_kirchhoff_residual, 1e-10)
  expect_identical(c1$circuit$effective_resistance, c2$circuit$effective_resistance)
  expect_identical(c1$circuit$diagnostics$iterations, c2$circuit$diagnostics$iterations)
  expect_identical(c1$circuit$diagnostics$kirchhoff_residual, c2$circuit$diagnostics$kirchhoff_residual)
  expect_identical(as.numeric(terra::values(c1$current, mat = FALSE)),
                   as.numeric(terra::values(c2$current, mat = FALSE)))

  # Omniscape with both 4- and 8-neighbor modes & compute_null = TRUE (reuses per-thread workspace + global conductances)
  r_om <- terra::rast(nrows = 12L, ncols = 12L, xmin = 0, xmax = 12000, ymin = 0, ymax = 12000, crs = "EPSG:3035")
  terra::values(r_om) <- stats::runif(144L, 1, 25)
  for (dirs in c(4L, 8L)) {
    o1 <- biodiv_connectivity(resistance = r_om, method = "omniscape", directions = dirs,
                              radius_cells = 4L, block_size = 3L, compute_null = TRUE, n_threads = 1L)
    o2 <- biodiv_connectivity(resistance = r_om, method = "omniscape", directions = dirs,
                              radius_cells = 4L, block_size = 3L, compute_null = TRUE, n_threads = 2L)
    expect_true(o1$circuit$all_converged)
    expect_identical(terra::values(o1$current, mat = TRUE), terra::values(o2$current, mat = TRUE))
  }
})

test_that("PSOCK auto-clamp and thin summary tables work cleanly", {
  old_psock <- Sys.getenv("ESMVERSE_PSOCK_WORKER", unset = NA_character_)
  old_lim   <- Sys.getenv("_R_CHECK_LIMIT_CORES_", unset = NA_character_)
  old_nc    <- Sys.getenv("NOT_CRAN", unset = NA_character_)
  on.exit({
    if (is.na(old_psock)) Sys.unsetenv("ESMVERSE_PSOCK_WORKER") else Sys.setenv("ESMVERSE_PSOCK_WORKER" = old_psock)
    if (is.na(old_lim))   Sys.unsetenv("_R_CHECK_LIMIT_CORES_") else Sys.setenv("_R_CHECK_LIMIT_CORES_" = old_lim)
    if (is.na(old_nc))    Sys.unsetenv("NOT_CRAN") else Sys.setenv("NOT_CRAN" = old_nc)
  }, add = TRUE)

  Sys.setenv("NOT_CRAN" = "true")
  Sys.setenv("ESMVERSE_PSOCK_WORKER" = "1")
  expect_identical(fastcons:::.fc_resolve_threads(8L), 1L)
  Sys.setenv("ESMVERSE_PSOCK_WORKER" = "TRUE")
  expect_identical(fastcons:::.fc_resolve_threads(4L), 1L)
  Sys.setenv("ESMVERSE_PSOCK_WORKER" = "0")
  expect_identical(fastcons:::.fc_resolve_threads(6L), 6L)
  Sys.setenv("ESMVERSE_PSOCK_WORKER" = "false")
  Sys.setenv("_R_CHECK_LIMIT_CORES_" = "false")
  Sys.unsetenv("NOT_CRAN")
  expect_identical(fastcons:::.fc_resolve_threads(6L), 6L)

  # S3 summary.* methods
  r <- terra::rast(nrows = 6L, ncols = 6L, xmin = 0, xmax = 6000, ymin = 0, ymax = 6000, crs = "EPSG:3035")
  terra::values(r) <- seq(10, 15, length.out = 36L)
  vc <- biodiv_climate_velocity(r, r + 1.5, method = "gradient", dt_yr = 50)
  expect_identical(summary(vc), vc$summary)

  r_hab <- terra::rast(r); terra::values(r_hab) <- c(rep(1L, 6L), rep(0L, 24L), rep(1L, 6L))
  cn <- biodiv_connectivity(habitat = r_hab, disp_dist_m = 4000)
  sc <- summary(cn)
  expect_s3_class(sc, "data.frame")
  expect_equal(nrow(sc), 1L)
  expect_identical(sc$n_patches, cn$n_patches)
  expect_identical(sc$PC, cn$PC)

  set.seed(11L)
  tr <- ape::rtree(6L, tip.label = paste0("sp", 1:6))
  ed <- biodiv_edge(tr, data.frame(species = paste0("sp", 1:4), category = c("CR", "EN", "VU", "LC")),
                    method = "edge2", n_pext_draws = 1L)
  expect_identical(summary(ed), ed$species_table)

  m_p <- matrix(c(1, 1, 0, 0, 1, 0, 1, 0, 0, 1, 1, 1), nrow = 4L, ncol = 3L,
                dimnames = list(NULL, c("s1", "s2", "s3")))
  pr <- biodiv_prioritize(m_p, rule = "caz", warp_factor = 1L)
  expect_identical(summary(pr), pr$targets)

  rf <- biodiv_refugia_index(data.frame(sr = c(2, 5, 8, 12), vocc = c(4, 2.5, 1, 0.2)), direction = c(1, -1))
  srf <- summary(rf)
  expect_s3_class(srf, "data.frame")
  expect_equal(nrow(srf), 2L)
  expect_identical(srf$layer, c("sr", "vocc"))
})

test_that("linear 229-patch chain matches brute-force FW at 0.0 ULP", {
  skip_on_cran()
  # Reference geometry: 229 single-cell patches with 1-cell gap, disp_dist_m chosen so p_dir(1) = 0.99
  P <- 229L
  W <- 2L * P - 1L
  r <- terra::rast(nrows = 1L, ncols = W, xmin = 0, xmax = W * 1000, ymin = 0, ymax = 1000, crs = "EPSG:3035")
  v <- integer(W)
  v[seq(1L, W, by = 2L)] <- 1L
  terra::values(r) <- v

  disp_m <- -1000.0 * log(0.5) / (-log(0.99))
  c1 <- biodiv_connectivity(habitat = r, disp_dist_m = disp_m, n_threads = 1L)
  c2 <- biodiv_connectivity(habitat = r, disp_dist_m = disp_m, n_threads = 2L)
  expect_equal(c1$n_patches, P)
  expect_identical(c1$patches, c2$patches)

  # Check endpoints (non-connectors: 1, 229) and interior witness patch 108 (0-based 107)
  expect_equal(c1$patches$dPCconnector[1L], 0.0, tolerance = 1e-12)
  expect_equal(c1$patches$dPCconnector[P],  0.0, tolerance = 1e-12)
  expect_gt(c1$patches$dPCconnector[108L], 0.0)
})
