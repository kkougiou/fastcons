comparison_fixture <- function(area = rep(1, 10), chosen = c("A", "D"),
                               mandatory = character(), eligible = rep(TRUE, length(area))) {
  ids <- LETTERS[seq_along(area)]
  units <- data.frame(pu_id = ids, eligible = eligible,
                      mandatory = ids %in% mandatory, area_km2 = area)
  features <- data.frame(feature_id = "habitat", source_id = "static", target = 1)
  problem <- list(units = units, features = features,
                  amount = matrix(1, length(ids), 1, dimnames = list(ids, "habitat")),
                  sources = data.frame(source_id = "static", invariant = TRUE))
  sol <- list(feasible = TRUE, solver_status = "timeout", features = features,
              selected = stats::setNames(ids %in% chosen, ids))
  cons_audit_milp_solution(sol, problem)
}

test_that("both selections use one complete provisional incumbent", {
  a <- comparison_fixture()
  rank <- stats::setNames(10:1, LETTERS[1:10])
  z <- cons_compare_caz_milp(rev(rank), a)
  expect_equal(z$top30_jaccard, 1/4)
  expect_equal(z$area_matched_jaccard, 1/3)
  expect_equal(z$top30$selected, c("A", "B", "C"))
  expect_equal(z$area_matched$selected, c("A", "B"))
  expect_true(z$top30$provisional && z$area_matched$provisional)
  expect_identical(cons_compare_caz_milp(rev(rank * 0), a), z)
  expect_error(cons_compare_caz_milp(rank[-1], a), "IDs")
  expect_error(cons_compare_caz_milp(c(rank[-1], B = 2), a), "IDs")
  rank[2] <- NA
  expect_error(cons_compare_caz_milp(rank, a), "finite")
  expect_error(cons_compare_caz_milp(rank, unclass(a)), "audit")
})

test_that("physical areas govern prefix, ties, residuals and union", {
  rank <- c(A = 4, B = 3, C = 2, D = 1)
  z <- cons_compare_caz_milp(rank, comparison_fixture(c(4, 3, 2, 1)))
  expect_equal(z$top30$target_km2, 3)
  expect_equal(z$top30$realised_km2, 4)
  expect_equal(z$top30$residual_km2, 1)
  expect_equal(z$top30_jaccard, 4/5)
  expect_equal(z$area_matched$target_km2, 5)
  expect_equal(z$area_matched$realised_km2, 4)
  expect_equal(z$area_matched$residual_km2, -1)
  tie <- cons_compare_caz_milp(rank, comparison_fixture(c(2, 2, 3, 3)))
  expect_equal(tie$top30$selected, "A")
  over <- cons_compare_caz_milp(rank, comparison_fixture(c(1, 2, 3, 4), "D", "D"))
  expect_equal(over$top30$selected, "D")
  expect_true(over$top30$mandatory_overrun)
  expect_false(over$area_matched$mandatory_overrun)
  expect_equal(over$top30$residual_km2, 1)
  expect_equal(over$top30_jaccard, 1)
})

test_that("empty unions stay undefined and ineligible units cannot enter", {
  a <- comparison_fixture(c(9, 1, 1, 100), character(), eligible = c(TRUE, TRUE, TRUE, FALSE))
  z <- cons_compare_caz_milp(c(A = 4, B = 3, C = 2), a)
  expect_true(is.na(z$area_matched_jaccard) && is.na(z$top30_jaccard))
  expect_equal(z$top30$target_km2, 3.3)
  expect_equal(z$area_matched$union_km2, 0)
  expect_error(cons_compare_caz_milp(c(A = 4, B = 3, D = 2), a), "IDs")
  a$units$selected[1] <- TRUE
  expect_error(cons_compare_caz_milp(c(A = 4, B = 3, C = 2), a), "area")
})
