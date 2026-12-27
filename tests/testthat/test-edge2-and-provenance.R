# Independent brute-force R oracle for Gumbs et al. (2023) PLOS Biology ED2 & EDGE2
brute_edge2_oracle <- function(tree, p_named) {
  nt <- length(tree$tip.label)
  nn <- tree$Nnode
  p_tip <- as.numeric(p_named[tree$tip.label])
  # Collect descendants of every node
  desc <- vector("list", nt + nn)
  for (i in seq_len(nt)) desc[[i]] <- i
  po <- ape::reorder.phylo(tree, "postorder")$edge
  for (r in seq_len(nrow(po))) {
    desc[[po[r, 1L]]] <- c(desc[[po[r, 1L]]], desc[[po[r, 2L]]])
  }
  ed2 <- numeric(nt)
  for (e in seq_len(nrow(tree$edge))) {
    child <- tree$edge[e, 2L]
    L <- tree$edge.length[e]
    d_tips <- desc[[child]]
    for (ti in d_tips) {
      others <- d_tips[d_tips != ti]
      prob_others <- if (length(others) == 0L) 1.0 else prod(p_tip[others])
      ed2[ti] <- ed2[ti] + L * prob_others
    }
  }
  names(ed2) <- tree$tip.label
  list(ED2 = ed2, EDGE2 = ed2 * stats::setNames(p_tip, tree$tip.label))
}

test_that("biodiv_edge method='edge2' matches brute-force Gumbs et al. (2023) oracle across binary, polytomy, p=0, and spatial cubes", {
  set.seed(4021L)
  # 1. Binary tree with background tips (verifying full-tree never silently pruned)
  tr_bin <- ape::rtree(40L, tip.label = paste0("S", 1:40))
  focal_sp <- paste0("S", 1:12)
  iucn_tbl <- data.frame(
    species = focal_sp,
    category = c("CR", "EN", "VU", "NT", "LC", "DD", "NE", "CR", "EN", "VU", "LC", "LC"),
    stringsAsFactors = FALSE
  )
  pmap <- c(LC = 0.060625, NT = 0.12125, VU = 0.2425, EN = 0.485, CR = 0.97, DD = 0.2425, NE = 0.2425)

  p_full_expected <- rep(0.060625, 40L)
  names(p_full_expected) <- tr_bin$tip.label
  p_full_expected[iucn_tbl$species] <- unname(pmap[iucn_tbl$category])
  orc <- brute_edge2_oracle(tr_bin, p_full_expected)

  res_det <- biodiv_edge(tr_bin, iucn_tbl, method = "edge2", pext_map = pmap, audit_pruned = TRUE)
  expect_s3_class(res_det, "biodiv_edge")
  expect_identical(res_det$metadata$method, "edge2")
  expect_lte(max(abs(res_det$species_table$ED2 - unname(orc$ED2[focal_sp]))), 1e-12)
  expect_lte(max(abs(res_det$species_table$EDGE2 - unname(orc$EDGE2[focal_sp]))), 1e-12)
  expect_true(all(res_det$species_table$ED2_inflation_ratio >= 1.0 - 1e-12))

  # 2. Polytomy + exact p = 0 edge case (division-free check!)
  tr_poly <- ape::read.tree(text = "((A:2.0,B:1.5,C:3.0):4.0,(D:1.0,E:2.5):3.5);")
  sp_poly <- tr_poly$tip.label
  p_zero_map <- c(A = 0.0, B = 0.485, C = 0.97, D = 0.0, E = 0.2425)
  orc_poly <- brute_edge2_oracle(tr_poly, p_zero_map)
  tbl_poly <- data.frame(species = sp_poly, category = c("LC", "EN", "CR", "LC", "VU"), stringsAsFactors = FALSE)
  res_poly <- biodiv_edge(tr_poly, tbl_poly, method = "edge2", pext_map = p_zero_map, audit_pruned = FALSE)
  expect_true(all(is.finite(res_poly$species_table$ED2)))
  expect_true(all(is.finite(res_poly$species_table$EDGE2)))
  expect_lte(max(abs(res_poly$species_table$ED2 - unname(orc_poly$ED2[sp_poly]))), 1e-12)
  expect_lte(max(abs(res_poly$species_table$EDGE2 - unname(orc_poly$EDGE2[sp_poly]))), 1e-12)
  # Exact check: A has p=0, so EDGE2(A)=0, and B/C get 0 contribution from internal branch 4.0 because sibling A has p=0!
  expect_identical(res_poly$species_table$EDGE2[1L], 0.0)
  expect_equal(res_poly$species_table$ED2[2L], 1.5, tolerance = 1e-12)
  expect_equal(res_poly$species_table$ED2[1L], 2.0 + 4.0 * 0.485 * 0.97, tolerance = 1e-12)

  # 3. Multi-draw GE2 uncertainty propagation preserves .Random.seed and yields ordered intervals
  set.seed(777L)
  snap_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  res_mc1 <- biodiv_edge(tr_bin, iucn_tbl, method = "edge2", n_pext_draws = 50L, seed = 42L)
  expect_identical(get(".Random.seed", envir = .GlobalEnv, inherits = FALSE), snap_seed)
  res_mc2 <- biodiv_edge(tr_bin, iucn_tbl, method = "edge2", n_pext_draws = 50L, seed = 42L)
  expect_identical(res_mc1$species_table, res_mc2$species_table)
  expect_true(all(res_mc1$species_table$EDGE2_q025 <= res_mc1$species_table$EDGE2))
  expect_true(all(res_mc1$species_table$EDGE2 <= res_mc1$species_table$EDGE2_q975))
  expect_true(all(is.finite(res_mc1$species_table$EDGE2)))

  # 4. Spatial bitset Sum_EDGE2 and dEDGE2 match matrix algebra & 1T == 2T (and 8T off-CRAN) bit-identically
  B0 <- matrix(rbinom(30L * 12L, 1L, 0.45), nrow = 30L, ncol = 12L, dimnames = list(NULL, focal_sp))
  B1 <- B0
  B1[, 1:2] <- 0L
  s1 <- biodiv_edge(tr_bin, iucn_tbl, cube = B0, fut_cube = B1, method = "edge2",
                    pext_map = pmap, n_threads = 1L)
  s2 <- biodiv_edge(tr_bin, iucn_tbl, cube = B0, fut_cube = B1, method = "edge2",
                    pext_map = pmap, n_threads = 2L)
  expect_identical(s1$spatial, s2$spatial)
  if (identical(Sys.getenv("NOT_CRAN"), "true")) {
    s8 <- biodiv_edge(tr_bin, iucn_tbl, cube = B0, fut_cube = B1, method = "edge2",
                      pext_map = pmap, n_threads = 8L)
    expect_identical(s1$spatial, s8$spatial)
  }
  expect_lte(max(abs(s1$spatial$Sum_EDGE2_cur - as.numeric(B0 %*% s1$species_table$EDGE2))), 1e-12)
  expect_lte(max(abs(s1$spatial$dEDGE2 - as.numeric((B1 - B0) %*% s1$species_table$EDGE2))), 1e-12)
  expect_true(all(s1$spatial$dEDGE2 <= 1e-12))
})

test_that("esmverse_meta provenance envelope is present across core fastcons functions", {
  set.seed(4022L)
  tr <- ape::rtree(8L, tip.label = paste0("sp", 1:8))
  req_keys <- c(
    "schema", "package", "pkg_version", "r_version", "platform",
    "null_model", "n_rand", "burnin_trades", "thin_trades", "n_chains",
    "multi_tree", "n_trees", "site_groups_mode", "n_threads", "seed", "parity_ref"
  )
  check_meta <- function(obj, label) {
    m <- attr(obj, "esmverse_meta")
    expect_true(is.list(m), info = label)
    expect_true(all(req_keys %in% names(m)), info = label)
    expect_identical(m$schema, "esmverse_meta_v1")
    expect_identical(m$package, "fastcons")
    expect_identical(m$pkg_version, as.character(utils::packageVersion("fastcons")))
  }

  occ <- data.frame(species = rep("sp1", 4L), lon = c(22.1, 22.2, 22.3, 22.15), lat = c(37.0, 37.1, 37.05, 37.12))
  check_meta(biodiv_iucn_critb(occ), "biodiv_iucn_critb")
  check_meta(biodiv_iucn_projected(data.frame(species = "sp1", PercLoss = 55)), "biodiv_iucn_projected")
  check_meta(biodiv_edge(tr, data.frame(species = tr$tip.label, category = rep("VU", 8L)), method = "edge2", n_pext_draws = 1L), "biodiv_edge")

  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4000, ymin = 0, ymax = 4000, crs = "EPSG:32634")
  terra::values(r) <- seq(0.1, 0.9, length.out = 16L)
  res_r <- biodiv_suitability_to_resistance(r)
  check_meta(res_r, "biodiv_suitability_to_resistance")
  hab <- terra::setValues(terra::rast(r), rep(c(1L, 0L), 8L))
  check_meta(biodiv_connectivity(habitat = hab, resistance = res_r), "biodiv_connectivity")

  expect_identical(length(setdiff(getNamespaceExports("fastcons"),
                                   c("cons_audit_milp_solution", "cons_compare_caz_milp"))), 17L)
})
