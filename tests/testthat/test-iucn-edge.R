test_that("biodiv_iucn_critb, biodiv_iucn_projected, and biodiv_edge enforce IUCN v16 and full-tree ED invariants", {
  set.seed(401)
  # 1. IUCN Criterion B built-in: narrow endemic vs widespread species
  occ <- rbind(
    data.frame(species = "NarrowEndemic", lon = c(22.35, 22.36), lat = c(36.95, 36.96)),
    data.frame(species = "Widespread",    lon = runif(25, 20.0, 26.0), lat = runif(25, 36.0, 41.0))
  )
  cb <- biodiv_iucn_critb(occ, method = "builtin", decline = "Decreasing", seed = 1L)
  expect_equal(nrow(cb), 2L)
  ne <- cb[cb$species == "NarrowEndemic", ]
  ws <- cb[cb$species == "Widespread", ]
  # <3 points: EOO is NA, EOO_eff == AOO (IUCN v16!)
  expect_true(is.na(ne$EOO_km2))
  expect_equal(ne$EOO_eff_km2, ne$AOO_km2)
  expect_equal(ne$Prelim_Cond_CritB_Cat, "CR")
  expect_equal(ws$Prelim_Cond_CritB_Cat, "LC")

  # 2. Projected suitability-reduction risk bands: 100% loss MUST be CR (100% loss), NEVER EX!
  src_mock <- data.frame(
    species = c("Sp1", "Sp2", "Sp3", "Sp4", "Sp5", "Sp6"),
    PercLoss = c(100.0, 82.0, 55.0, 35.0, 22.0, 5.0),
    base_cat = c("LC", "VU", "EN", "LC", "LC", "NT"),
    stringsAsFactors = FALSE
  )
  pr <- biodiv_iucn_projected(src_mock, loss_col = "PercLoss", baseline_col = "base_cat")
  expect_identical(pr$projected_category, c("CR", "CR", "EN", "VU", "NT", "LC"))
  expect_identical(pr$zero_suitability_flag, c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE))
  expect_identical(pr$projected_label[1L], "CR (100% loss)")
  expect_false(any(pr$projected_category == "EX", na.rm = TRUE))
  expect_identical(pr$combined_category, c("CR", "CR", "EN", "VU", "NT", "NT"))

  # 3. Full-phylogeny Fair-Proportion ED exactness + pruned-tree inflation audit + spatial Sum EDGE / dEDGE
  full_tr <- ape::rtree(100L, tip.label = paste0("T", 1:100))
  focal_sp <- paste0("T", 1:15)
  iucn_tbl <- data.frame(
    species  = focal_sp,
    category = c("CR", "EN", "VU", "NT", "LC", "DD", "NE", rep("LC", 8L)),
    stringsAsFactors = FALSE
  )

  # Direct brute-force Fair-Proportion ED verification on full_tr (sum of L_e / n_desc along root path)
  # Check invariant: sum of ED across ALL tips in full_tr MUST equal exact sum(full_tr$edge.length)!
  ed_all_100 <- fastcons:::.fc_fair_proportion_ed(full_tr)
  expect_lt(abs(sum(ed_all_100) - sum(full_tr$edge.length)), 1e-11)

  # Spatial bitset Sum EDGE & dEDGE
  B0 <- matrix(rbinom(40L * 15L, 1L, 0.4), nrow = 40L, ncol = 15L, dimnames = list(NULL, focal_sp))
  B1 <- B0; B1[, 1:3] <- 0L # lose top 3 threatened species -> dEDGE <= 0 everywhere!
  edg <- biodiv_edge(full_tr, iucn_tbl, cube = B0, fut_cube = B1, audit_pruned = TRUE, n_threads = 2L)
  expect_s3_class(edg, "biodiv_edge")
  # DD and NE get NA EDGE cleanly
  expect_true(all(is.na(edg$species_table$EDGE[edg$species_table$category %in% c("DD", "NE")])))
  # Pruned-tree ED must strictly exceed full-tree ED (inflation > 1.0)!
  expect_true(all(edg$species_table$ED_inflation_ratio > 1.0))
  # Exact spatial Sum EDGE & dEDGE parity vs direct matrix multiplication
  e_clean <- ifelse(is.finite(edg$species_table$EDGE), edg$species_table$EDGE, 0)
  expect_lt(max(abs(edg$spatial$Sum_EDGE_cur - as.numeric(B0 %*% e_clean))), 1e-12)
  expect_lt(max(abs(edg$spatial$dEDGE - as.numeric((B1 - B0) %*% e_clean))), 1e-12)
  expect_true(all(edg$spatial$dEDGE <= 1e-12))
})
