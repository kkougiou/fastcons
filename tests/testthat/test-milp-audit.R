milp_fixture <- function() {
  units <- data.frame(pu_id = LETTERS[1:4], area_km2 = c(4, 3, 2, 1),
                      eligible = c(TRUE, TRUE, TRUE, FALSE), mandatory = c(TRUE, FALSE, FALSE, FALSE))
  features <- data.frame(feature_id = c("oak_ssp245", "rocks", "unused"),
                         target = c(10, 4, 0), source_id = c("file1", "file2", "file3"))
  sources <- data.frame(source_id = c("file2", "file3", "file1"),
                        invariant = c(TRUE, TRUE, FALSE), ssp = c(NA, NA, "ssp245"))
  amount <- matrix(c(3, 5, 2, 0, 1, 0, 0, 0, 9, 0, 0, 0), 4,
                   dimnames = list(units$pu_id, features$feature_id))
  problem <- list(units = units, features = features, amount = amount[4:1, 3:1], sources = sources)
  sol <- list(selected = c(C = TRUE, A = TRUE, D = FALSE, B = FALSE),
              features = features[3:1, c("feature_id", "source_id")],
              feasible = TRUE, solver_status = "timeout", requested_gap = .01,
              objective_value = 22, diagnostics_verified = TRUE)
  list(sol = sol, problem = problem, expected_ssp = "ssp245")
}

test_that("a feasible timeout retains independent measurements and missing diagnostics", {
  x <- milp_fixture()
  a <- do.call(cons_audit_milp_solution, x)
  expect_true(all(c("solver_status", "achieved_gap", "objective_value", "runtime_sec",
                    "mean_shortfall", "max_shortfall", "n_unmet_targets", "area_km2",
                    "area_pct", "expected_ssp", "pathway_verified", "optimality_verified") %in% names(a)))
  expect_identical(a$solver_status, "timeout")
  expect_true(a$provisional && a$pathway_verified && !a$optimality_verified)
  expect_true(is.na(a$achieved_gap) && is.na(a$runtime_sec))
  expect_equal(a$objective_value, 22)
  expect_equal(a$area_km2, 6)
  expect_equal(a$area_pct, 600/9)
  expect_equal(a$mean_shortfall, .625)
  expect_equal(a$max_shortfall, .75)
  expect_equal(a$n_unmet_targets, 2)
  expect_equal(a$excluded_features, "unused")
  expect_equal(a$coverage$achieved, c(5, 1, 9))
  x$problem$features$target[] <- 0
  b <- do.call(cons_audit_milp_solution, x)
  expect_true(is.na(b$mean_shortfall) && is.na(b$max_shortfall))
  expect_equal(b$n_unmet_targets, 0)
})

test_that("source identity overrides a plausible feature label", {
  x <- milp_fixture()
  x$problem$sources$ssp[3] <- "ssp585"
  expect_error(do.call(cons_audit_milp_solution, x), "SSP")
  x <- milp_fixture()
  x$sol$features$source_id[1] <- "file2"
  expect_error(do.call(cons_audit_milp_solution, x), "source")
  x <- milp_fixture()
  x$problem$sources <- x$problem$sources[-1, ]
  expect_false(do.call(cons_audit_milp_solution, x)$pathway_verified)
  x <- milp_fixture()
  x$sol$features$source_id <- NULL
  expect_false(do.call(cons_audit_milp_solution, x)$pathway_verified)
  x <- milp_fixture()
  x$expected_ssp <- NULL
  expect_false(do.call(cons_audit_milp_solution, x)$pathway_verified)
  x$problem$sources$invariant[] <- TRUE
  x$problem$sources$ssp[] <- NA
  expect_true(do.call(cons_audit_milp_solution, x)$pathway_verified)
})

test_that("only documented optimality survives the audit", {
  x <- milp_fixture()
  x$sol$solver_status <- "optimal"
  expect_false(do.call(cons_audit_milp_solution, x)$optimality_verified)
  x$sol$achieved_gap <- 0
  x$sol$runtime_sec <- 4
  expect_true(do.call(cons_audit_milp_solution, x)$optimality_verified)
  x$sol$diagnostics_verified <- FALSE
  expect_true(do.call(cons_audit_milp_solution, x)$provisional)
  x$sol$solver_status <- "infeasible"
  expect_error(do.call(cons_audit_milp_solution, x), "feasible")
  x <- milp_fixture()
  x$sol$feasible <- FALSE
  expect_error(do.call(cons_audit_milp_solution, x), "feasible")
  x$sol$feasible <- NULL
  expect_error(do.call(cons_audit_milp_solution, x), "feasible")
})

test_that("mismatched and invalid supports are rejected", {
  for (field in c("selected", "features", "amount", "mandatory", "eligible", "area", "target")) {
    x <- milp_fixture()
    switch(field,
           selected = names(x$sol$selected)[1] <- "X",
           features = x$sol$features$feature_id[1] <- "rocks",
           amount = colnames(x$problem$amount)[1] <- "X",
           mandatory = x$sol$selected["A"] <- FALSE,
           eligible = x$sol$selected["D"] <- TRUE,
           area = x$problem$units$area_km2[1] <- NA,
           target = x$problem$features$target[1] <- -1)
    expect_error(do.call(cons_audit_milp_solution, x))
  }
})

test_that("a claimed pathway cannot contradict the source register", {
  x <- milp_fixture()
  x$sol$features$ssp <- c(NA, NA, "ssp585")
  expect_error(do.call(cons_audit_milp_solution, x), "SSP")
  x <- milp_fixture()
  x$problem$features$ssp <- c("ssp585", NA, NA)
  expect_error(do.call(cons_audit_milp_solution, x), "SSP")
  x <- milp_fixture()
  x$expected_ssp <- NULL
  x$sol$features$ssp <- c(NA, NA, "ssp585")
  expect_error(do.call(cons_audit_milp_solution, x), "SSP")
})
