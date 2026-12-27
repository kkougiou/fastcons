test_that("fastcons API and dependency contracts are exact", {
  expected <- c(
    "biodiv_biotic_refugia",
    "biodiv_biotic_velocity",
    "biodiv_climate_rep",
    "biodiv_climate_stability",
    "biodiv_climate_velocity",
    "biodiv_connectivity",
    "biodiv_edge",
    "biodiv_functional_refugia",
    "biodiv_iucn_critb",
    "biodiv_iucn_projected",
    "biodiv_mce",
    "biodiv_med",
    "biodiv_multidim_velocity",
    "biodiv_prioritize",
    "biodiv_refugia_index",
    "biodiv_suitability_to_resistance",
    "cons_audit_milp_solution",
    "cons_compare_caz_milp",
    "fastcons_has_openmp"
  )
  expect_identical(sort(getNamespaceExports("fastcons")), expected)
  description <- utils::packageDescription("fastcons")
  imports <- trimws(gsub("\\s*\\([^)]*\\)", "", strsplit(description$Imports, ",")[[1L]]))
  expect_true("fastbiodiv" %in% imports)
  expect_false(any(c("ggplot2", "grid", "raster", "sp", "rgdal", "rgeos", "dismo",
                     "RandomFields", "NLMR", "RcppArmadillo", "RcppEigen", "RSpectra") %in% imports))
  expect_identical(description$License, "GPL-3")
})
