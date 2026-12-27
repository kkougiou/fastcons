.reference_dense_circuit <- function(resistance, rows, columns, sources, targets) {
  n <- length(resistance)
  cell_row <- rep(seq_len(rows), each = columns)
  cell_col <- rep(seq_len(columns), times = rows)
  separation <- sqrt(outer(cell_row, cell_row, "-")^2 + outer(cell_col, cell_col, "-")^2)
  conductance <- matrix(0.0, n, n)
  supported <- outer(is.finite(resistance), is.finite(resistance), "&")
  neighbours <- which(separation > 0 & separation <= sqrt(2) & supported)
  combined <- outer(resistance, resistance, "+")
  conductance[neighbours] <- 2.0 / (separation[neighbours] * combined[neighbours])
  laplacian <- diag(rowSums(conductance)) - conductance
  current <- ifelse(is.finite(resistance), 0.0, NA_real_)
  pairwise <- is.null(targets)
  if (pairwise) targets <- sources
  reff <- matrix(0.0, length(sources), length(targets))
  for (i in seq_along(sources)) {
    for (j in seq_along(targets)) {
      s <- sources[i]
      t <- targets[j]
      if (s == t || (pairwise && i > j)) next
      connected <- s
      repeat {
        adjacent <- which(colSums(conductance[connected, , drop = FALSE]) > 0)
        next_connected <- sort(unique(c(connected, adjacent)))
        if (identical(connected, next_connected)) break
        connected <- next_connected
      }
      if (!t %in% connected) {
        reff[i, j] <- Inf
        if (pairwise) reff[j, i] <- Inf
        next
      }
      keep <- setdiff(connected, t)
      factor <- chol(laplacian[keep, keep, drop = FALSE])
      voltage <- numeric(n)
      voltage[keep] <- backsolve(factor, forwardsolve(t(factor), as.numeric(keep == s)))
      reff[i, j] <- voltage[s]
      if (pairwise) reff[j, i] <- voltage[s]
      edge_current <- conductance * abs(outer(voltage, voltage, "-"))
      injection <- as.numeric(seq_len(n) %in% c(s, t))
      current <- current + 0.5 * (rowSums(edge_current) + injection)
    }
  }
  list(effective_resistance = reff, current = current)
}

test_that("single-ground IC(0) matches dense Cholesky for both terminal layouts", {
  solve_network <- getFromNamespace("circuit_solve_cpp", "fastcons")
  rows <- 5L
  columns <- 7L
  n <- rows * columns
  src <- c(1L, 3L, 7L, 17L, 20L, 35L)
  dst <- c(1L, 8L, 19L, 21L, 35L)
  open <- rep(1.0, n)
  islands <- open
  islands[seq(4, n, by = columns)] <- NA_real_
  for (grid in list(open, islands, replace(open, seq(4, n, by = columns), 10000.0))) {
    for (pairwise in c(TRUE, FALSE)) {
      target <- if (pairwise) integer() else dst
      native <- function(threads) {
        solve_network(grid, rows, columns, rep(1.0, rows), 1.0, 8L,
                      src, target, pairwise, tol = 1e-13, n_threads = threads,
                      superposition = TRUE)
      }
      actual <- native(1L)
      expect_identical(actual, native(2L))
      if (identical(Sys.getenv("NOT_CRAN"), "true")) {
        expect_identical(actual, native(4L))
      }
      expect_equal(actual$n_other_fallback, 0)
      oracle <- .reference_dense_circuit(grid, rows, columns, src,
                                      if (pairwise) NULL else target)
      finite <- is.finite(oracle$effective_resistance) & oracle$effective_resistance > 0
      expect_identical(is.infinite(actual$effective_resistance), is.infinite(oracle$effective_resistance))
      expect_lt(max(abs(actual$effective_resistance[finite] / oracle$effective_resistance[finite] - 1)),
                1e-9)
      expect_equal(actual$current, oracle$current, tolerance = 1e-9)
      expect_lte(max(actual$diagnostics$kirchhoff_residual), 1e-13)
      expect_true(all(actual$diagnostics$converged))
    }
  }
})

test_that("GBC-F01: ill-conditioned barriers warn and keep identifiable fallback output", {
  solve_network <- getFromNamespace("circuit_solve_cpp", "fastcons")
  r <- terra::rast(nrows = 3, ncols = 5, xmin = 500000, xmax = 500005,
                   ymin = 4000000, ymax = 4000003, crs = "EPSG:32634")
  for (contrast in c(1e9, 1e12, 1e15)) {
    resistance <- replace(rep(1.0, 15), c(3, 8, 13), contrast)
    terra::values(r) <- resistance
    expected <- solve_network(resistance, 3L, 5L, rep(1.0, 3L), 1.0, 8L,
                              1L, 15L, FALSE, tol = 1e-13, max_iter = 300L)
    observed_warnings <- character()
    actual <- withCallingHandlers(
      biodiv_connectivity(resistance = r, method = "circuit", sources = 1L, targets = 15L,
                          tol = 1e-13, max_iter = 300L),
      warning = function(condition) {
        observed_warnings <<- c(observed_warnings, conditionMessage(condition))
        invokeRestart("muffleWarning")
      }
    )
    expect_true(any(grepl("fell back to pairwise Jacobi-PCG", observed_warnings, fixed = TRUE)))
    expect_identical(actual$circuit$n_fallback_components, 1L)
    expect_identical(unname(actual$circuit$effective_resistance), expected$effective_resistance)
    expect_identical(actual$circuit$diagnostics, expected$diagnostics)
  }
})
