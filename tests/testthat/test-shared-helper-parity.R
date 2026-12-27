# Copied-helper equality tests against fastbiodiv source counterparts

test_that("copied dijkstra_corridor_cpp equals fastbiodiv:::dijkstra_corridor_cpp bit-identically", {
  skip_if_not_installed("fastbiodiv")
  H <- 6L; W <- 7L
  set.seed(601L)
  rv <- stats::runif(H * W, 1.0, 10.0)
  rv[c(10L, 17L, 24L)] <- NA_real_
  dx <- rep(100.0, H)
  dy <- 100.0
  a <- fastcons:::dijkstra_corridor_cpp(rv, H, W, dx, dy, c(1L, 8L), c(35L, 42L))
  b <- fastbiodiv:::dijkstra_corridor_cpp(rv, H, W, dx, dy, c(1L, 8L), c(35L, 42L))
  expect_identical(a, b)
})

test_that("copied fair_proportion_ed_cpp and .fc_fair_proportion_ed equal fastbiodiv counterparts", {
  skip_if_not_installed("fastbiodiv")
  set.seed(602L)
  tr <- ape::rtree(25L, tip.label = paste0("sp", 1:25))
  a <- fastcons:::.fc_fair_proportion_ed(tr)
  b <- fastbiodiv:::.fb_fair_proportion_ed(tr)
  expect_identical(a, b)

  ac <- fastcons:::fair_proportion_ed_cpp(
    as.integer(tr$edge[, 1L] - 1L), as.integer(tr$edge[, 2L] - 1L),
    as.numeric(tr$edge.length), length(tr$tip.label), as.integer(tr$Nnode)
  )
  bc <- fastbiodiv:::fair_proportion_ed_cpp(
    as.integer(tr$edge[, 1L] - 1L), as.integer(tr$edge[, 2L] - 1L),
    as.numeric(tr$edge.length), length(tr$tip.label), as.integer(tr$Nnode)
  )
  expect_identical(ac, bc)
})

test_that("copied pack_edge_desc_u64_cpp and .fc_prepare_tree_bits equal fastbiodiv counterparts", {
  skip_if_not_installed("fastbiodiv")
  set.seed(603L)
  tr <- ape::rtree(15L, tip.label = paste0("sp", 1:15))
  sp_sub <- paste0("sp", c(1L, 3L, 5L, 7L, 9L, 12L))
  expect_identical(
    fastcons:::.fc_prepare_tree_bits(tr, sp_sub),
    fastbiodiv:::.fb_prepare_tree_bits(tr, sp_sub)
  )
  dl <- list(c(1L, 2L), c(3L, 4L, 5L), c(1L, 6L))
  expect_identical(
    fastcons:::pack_edge_desc_u64_cpp(dl, 6L),
    fastbiodiv:::pack_edge_desc_u64_cpp(dl, 6L)
  )
})

test_that("copied geometry & seed helpers equal fastbiodiv counterparts", {
  skip_if_not_installed("fastbiodiv")
  r_utm <- terra::rast(nrows = 5, ncols = 6, xmin = 0, xmax = 6000, ymin = 0, ymax = 5000, crs = "EPSG:32634")
  terra::values(r_utm) <- 1.0
  r_ll <- terra::rast(nrows = 5, ncols = 6, xmin = 20, xmax = 26, ymin = 36, ymax = 41, crs = "EPSG:4326")
  terra::values(r_ll) <- 1.0

  expect_identical(fastcons:::.fc_projected_linear_unit_m(r_utm), fastbiodiv:::.fb_projected_linear_unit_m(r_utm))
  expect_identical(fastcons:::.fc_grid_metrics(r_utm, compute_area = TRUE), fastbiodiv:::.fb_grid_metrics(r_utm, compute_area = TRUE))
  expect_identical(fastcons:::.fc_grid_metrics(r_ll,  compute_area = TRUE), fastbiodiv:::.fb_grid_metrics(r_ll,  compute_area = TRUE))

  gm <- list(nrow = 5L, ncol = 6L, ext = c(0, 6000, 0, 5000), crs = "EPSG:32634")
  t1 <- fastcons:::.fc_template_from_meta(gm)
  t2 <- fastbiodiv:::.fb_template_from_meta(gm)
  expect_true(terra::compareGeom(t1, t2, stopOnError = FALSE))

  v1 <- fastcons:::.fc_with_seed(99L, stats::runif(5L))
  v2 <- fastbiodiv:::.fb_with_seed(99L, stats::runif(5L))
  expect_identical(v1, v2)
})
