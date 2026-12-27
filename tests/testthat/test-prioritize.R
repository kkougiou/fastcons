test_that("biodiv_prioritize CAZ/ABF ranks core cells, honors locked_in PAs, and exports prioritizr inputs", {
  r <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10, ymin = 0, ymax = 10, crs = "EPSG:3857")
  sp_nms <- paste0("sp_", 1:8)
  m <- matrix(0L, nrow = 100L, ncol = 8L, dimnames = list(NULL, sp_nms))
  m[1:2, 1] <- 1L
  for (s in 2:8) m[seq(1, 100, by = s), s] <- 1L
  st <- terra::rast(lapply(1:8, function(s) terra::setValues(r, m[, s])))
  names(st) <- sp_nms

  pr_caz <- biodiv_prioritize(st, rule = "caz", warp_factor = 1L, as_raster = TRUE, export_prioritizr = TRUE, n_threads = 2L)
  expect_s3_class(pr_caz, "biodiv_priority")
  expect_true(all(pr_caz$priority_rank[1:2] > 0.90))
  expect_true(all(diff(pr_caz$curves$mean_prop) >= -1e-12))
  expect_equal(pr_caz$curves$mean_prop[101], 1.0, tolerance = 1e-12)
  expect_true(inherits(pr_caz$raster, "SpatRaster"))
  expect_true(inherits(pr_caz$prioritizr_inputs$features, "SpatRaster"))

  lk <- rep(FALSE, 100L); lk[90:95] <- TRUE
  pr_lk <- biodiv_prioritize(st, rule = "abf", locked_in = lk, warp_factor = 1L)
  expect_true(min(pr_lk$priority_rank[90:95], na.rm = TRUE) > max(pr_lk$priority_rank[!(1:100 %in% 90:95)], na.rm = TRUE))
})

test_that("biodiv_prioritize(tree=...) maximizes conserved evolutionary history on imbalanced phylogenies", {
  nwk <- "(sp1:20.0,((((sp2:0.2,sp3:0.2):0.2,(sp4:0.2,sp5:0.2):0.2):0.2,((sp6:0.2,sp7:0.2):0.2,sp8:0.2):0.2):0.2):0.5);"
  tr <- ape::read.tree(text = nwk)

  mat <- matrix(0L, nrow = 50L, ncol = 8L, dimnames = list(NULL, paste0("sp", 1:8)))
  mat[1:5, 1L] <- 1L
  mat[6:35, 2:5] <- 1L
  mat[21:50, 5:8] <- 1L

  p_tip <- biodiv_prioritize(mat, rule = "abf", abf_z = 0.5, warp_factor = 1L)
  p_phy <- biodiv_prioritize(mat, rule = "abf", tree = tr, abf_z = 0.5, warp_factor = 1L)

  expect_s3_class(p_phy, "biodiv_priority")
  expect_true(p_phy$metadata$phylogenetic)
  expect_s3_class(p_phy$phylo_curves, "data.frame")
  expect_equal(nrow(p_phy$phylo_targets), 3L)

  top5_phy <- order(p_phy$priority_rank, decreasing = TRUE)[1:5]
  expect_true(any(top5_phy %in% 1:5))
  expect_gt(mean(p_phy$priority_rank[1:5]), mean(p_tip$priority_rank[1:5]))

  # Also test branch prioritization with explicit sp_weights (exercises fastbiodiv::biodiv_unpack path)
  w_sp <- stats::setNames(c(2.0, rep(1.0, 7L)), paste0("sp", 1:8))
  p_phy_w <- biodiv_prioritize(mat, rule = "abf", tree = tr, sp_weights = w_sp, abf_z = 0.5, warp_factor = 1L)
  expect_s3_class(p_phy_w, "biodiv_priority")
  expect_true(all(is.finite(p_phy_w$priority_rank)))
})

test_that("v0.5.0 biodiv_prioritize export_only skips ranking, validates geometry, and documents units", {
  set.seed(5003)
  nr <- 10L; nc <- 10L; n_sp <- 4L
  sp_nms <- paste0("sp", seq_len(n_sp))
  stk <- terra::rast(lapply(seq_len(n_sp), function(s) {
    r <- terra::rast(nrows = nr, ncols = nc, xmin = 0, xmax = 10000, ymin = 0, ymax = 10000, crs = "EPSG:3035")
    terra::values(r) <- rbinom(nr * nc, 1L, 0.35)
    names(r) <- sp_nms[s]
    r
  }))
  r_cost <- terra::rast(stk[[1L]]); terra::values(r_cost) <- runif(nr * nc, 1, 5)
  r_lk   <- terra::rast(stk[[1L]]); terra::values(r_lk)   <- as.integer(seq_len(nr * nc) <= 10L)

  ex <- biodiv_prioritize(stk, cell_cost = r_cost, locked_in = r_lk,
                          sp_weights = c(sp1 = 2, sp2 = 1, sp3 = 1.5, sp4 = 0.5),
                          export_prioritizr = TRUE, export_only = TRUE)
  expect_s3_class(ex, "biodiv_priority")
  expect_true(isTRUE(ex$metadata$export_only))
  expect_null(ex$priority_rank)
  expect_null(ex$curves)
  expect_null(ex$targets)
  expect_s4_class(ex$prioritizr_inputs$cost, "SpatRaster")
  expect_s4_class(ex$prioritizr_inputs$features, "SpatRaster")
  expect_s4_class(ex$prioritizr_inputs$locked_in, "SpatRaster")
  expect_equal(names(ex$prioritizr_inputs$features), sp_nms)
  expect_identical(ex$prioritizr_inputs$units$feature_units, "binary_presence_absence_0_1")
  expect_true(nzchar(ex$prioritizr_inputs$units$target_unit_note))
  expect_output(print(ex), "export_only=TRUE")

  expect_error(biodiv_prioritize(stk, export_prioritizr = FALSE, export_only = TRUE), "export_prioritizr")

  r_bad <- terra::rast(nrows = nr, ncols = nc, xmin = 500, xmax = 10500, ymin = 0, ymax = 10000, crs = "EPSG:3035")
  terra::values(r_bad) <- 1
  expect_error(biodiv_prioritize(stk, cell_cost = r_bad, export_prioritizr = TRUE, export_only = TRUE), "geometry")
  expect_error(biodiv_prioritize(stk, locked_in = r_bad, export_prioritizr = TRUE, export_only = TRUE), "geometry")
})

test_that("v0.4.1 M16/M17: empty community and rescaled branch lengths in biodiv_prioritize", {
  tr <- ape::read.tree(text = "((a:1,b:2):3,c:4);")
  M_zero <- matrix(0L, nrow = 10, ncol = 3, dimnames = list(NULL, c("a", "b", "c")))
  pr_z <- biodiv_prioritize(M_zero, tree = tr, rule = "caz")
  expect_equal(nrow(pr_z$phylo_curves), 101L)
  expect_true(all(pr_z$phylo_curves$pd_weighted_prop == 0.0))

  M_sing <- diag(1L, 3L); colnames(M_sing) <- c("a", "b", "c")
  tr_tiny <- tr; tr_tiny$edge.length <- tr$edge.length * 1e-12
  p1 <- biodiv_prioritize(M_sing, tree = tr, rule = "abf")
  p2 <- biodiv_prioritize(M_sing, tree = tr_tiny, rule = "abf")
  expect_equal(p1$priority_rank, p2$priority_rank, tolerance = 1e-12)
})
