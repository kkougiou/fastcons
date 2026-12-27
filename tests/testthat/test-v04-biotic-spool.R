test_that("multi-window velocity preserves directed fields and species-order aggregation", {
  engine <- fastcons:::biotic_velocity_pixel_cpp
  height <- 16L
  width <- 18L
  cell <- seq_len(height * width) - 1L
  row <- cell %/% width
  col <- cell %% width
  make_stack <- function(shift) {
    out <- vapply(seq_len(7L), function(species) {
      as.integer(((row + species) %% 5L < 2L) & ((col + shift * species) %% 9L < 5L))
    }, integer(length(cell)))
    if (shift != 0L) out[, 6L] <- 0L
    out
  }
  current <- make_stack(0L)
  future <- make_stack(1L)
  resistance <- rep(1, length(cell))
  resistance[col == 4L & row != 7L] <- NA_real_
  resistance[row %in% c(9L, 10L) & is.finite(resistance)] <- 8
  budget <- 1024L
  allocation <- c("cell_windows", "destination_peak_bytes", "spool_buffer_bytes")
  previous_spools <- list.files(tempdir(), pattern = "^biotic-velocity-")
  for (mode in c("edt", "barrier", "kdtree", "spherical")) {
    lonlat <- identical(mode, "spherical")
    x <- if (lonlat) 20 + .01 * col else 1000 * col
    y <- if (lonlat) 38 - .01 * row else -1000 * row
    distance_code <- switch(mode, barrier = 1L, kdtree = 2L, 0L)
    arguments <- list(cur_bin = current, fut_bin = future, H = height, W = width,
                      dx_row_m = rep(1000, height), dy_m = 1000, x_coord = x, y_coord = y,
                      is_lonlat = lonlat, dist_mode = distance_code, res_grid = resistance,
                      dt_yr = 20, max_dist_km = 5, keep_species_matrices = TRUE,
                      assessable = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE))
    single <- do.call(engine, c(arguments, list(n_threads = 1L)))
    expect_identical(single$cell_windows, 1L)
    expect_identical(single$directed_searches, 10)
    expect_identical(single$extinct_flag[6:7], c(TRUE, NA))
    for (threads in c(1L, 2L)) {
      multi <- do.call(engine, c(arguments, list(n_threads = threads, destination_budget_bytes = budget)))
      expect_gte(multi$cell_windows, 3L)
      expect_lte(multi$destination_peak_bytes, budget)
      expect_lte(multi$spool_buffer_bytes, 512 * 1024)
      expect_identical(multi$directed_searches, single$directed_searches)
      fields <- setdiff(names(single), allocation)
      expect_true(identical(multi[fields], single[fields], num.eq = FALSE, single.NA = FALSE),
                  info = paste(mode, threads))
    }
  }
  expect_identical(list.files(tempdir(), pattern = "^biotic-velocity-"), previous_spools)
})
