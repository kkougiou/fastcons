test_that("colliding velocity quantiles generate distinct columns and duplicate quantiles error", {
  r0 <- terra::rast(nrows = 6L, ncols = 6L, xmin = 0, xmax = 6000, ymin = 0, ymax = 6000, crs = "EPSG:2100")
  r1 <- r0
  vals0 <- seq(0.1, 0.9, length.out = 36L)
  vals1 <- c(vals0[7:36], vals0[1:6])
  terra::values(r0) <- vals0
  terra::values(r1) <- vals1
  names(r0) <- "spA"
  names(r1) <- "spA"

  # Duplicate quantiles rejected cleanly
  expect_error(
    biodiv_biotic_velocity(r0, r1, dt_yr = 50, mode = "distribution", quants = c(0.50, 0.50)),
    "duplicate"
  )

  # Distinct closely spaced quantiles that round to same integer % produce distinct columns (A44)
  bv <- biodiv_biotic_velocity(r0, r1, dt_yr = 50, mode = "distribution",
                               quants = c(0.501, 0.504), n_threads = 1L)
  q_cols <- grep("^ns_q.*_vel$", names(bv$summary), value = TRUE)
  expect_length(q_cols, 2L)
  expect_false(anyDuplicated(names(bv$summary)) > 0L)
})

test_that("duplicate or blank species names in biodiv_biotic_velocity() are rejected", {
  r0 <- terra::rast(nrows = 6L, ncols = 6L, xmin = 0, xmax = 6000, ymin = 0, ymax = 6000, crs = "EPSG:2100")
  r_cur <- c(r0, r0)
  terra::values(r_cur[[1L]]) <- seq(0.1, 0.9, length.out = 36L)
  terra::values(r_cur[[2L]]) <- rev(seq(0.1, 0.9, length.out = 36L))
  names(r_cur) <- c("sp_dup", "sp_dup")
  r_fut <- r_cur

  expect_error(
    biodiv_biotic_velocity(r_cur, r_fut, dt_yr = 50, mode = "distribution", n_threads = 1L),
    "unique"
  )

  names(r_cur) <- c("spA", "")
  names(r_fut) <- c("spA", "")
  expect_error(
    biodiv_biotic_velocity(r_cur, r_fut, dt_yr = 50, mode = "distribution", n_threads = 1L),
    "unique|non-empty"
  )
  # Also test named list input with duplicate or blank species names (A45)
  sp_dup_list <- stats::setNames(list(c(r_cur[[1L]], r_fut[[1L]]), c(r_cur[[2L]], r_fut[[2L]])), c("sp_dup", "sp_dup"))
  expect_error(
    biodiv_biotic_velocity(sp_dup_list, times = c(2000, 2050), mode = "distribution", n_threads = 1L),
    "Duplicate"
  )
  sp_blank_list <- stats::setNames(list(c(r_cur[[1L]], r_fut[[1L]]), c(r_cur[[2L]], r_fut[[2L]])), c("spA", ""))
  expect_error(
    biodiv_biotic_velocity(sp_blank_list, times = c(2000, 2050), mode = "distribution", n_threads = 1L),
    "non-empty"
  )
})
