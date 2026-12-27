#' Functional climate refugia across dispersal thresholds and models
#'
#' Calculates forward and backward biotic velocities once per future
#' climate model and applies the same set of dispersal thresholds to each.
#' The dominant refugium classes use [biodiv_biotic_refugia()]. Across
#' models, consensus reports the unique modal class and the fraction of
#' valid models that support it. Cells with tied modal classes are missing
#' in the consensus class raster.
#'
#' @param cur Baseline presence `SpatRaster` with a layer per species.
#' @param fut Future presence `SpatRaster` or a list of aligned future
#'   presence stacks in the same species order.
#' @param dispersal_km_yr Vector of non-negative threshold velocities.
#'   `NULL` uses each species' empirical cutoff.
#' @param dt_yr Elapsed years between baseline and future.
#' @param n_threads Number of OpenMP threads.
#' @param ... Weighting and cutoff arguments to [biodiv_biotic_refugia()].
#' @return A list of model-by-threshold results and aligned consensus
#'   rasters, one pair of class and agreement layers per threshold.
#' @references
#' Liu, S., Han, Q., Zhang, P., Zhang, S., Wang, Y. & Jin, L. (2025). Biotic
#' Velocity Identifies Potential Climate Refugia Beyond Climate Velocity
#' Estimates. *Global Ecology and Biogeography*, 34(11), e70157.
#' <https://doi.org/10.1111/geb.70157>.
#' @export
biodiv_functional_refugia <- function(cur, fut, dispersal_km_yr = NULL,
                                      dt_yr = 50, n_threads = 1L, ...) {
  models <- if (inherits(fut, "SpatRaster")) list(fut) else fut
  if (!is.list(models) || !length(models) ||
      !all(vapply(models, inherits, logical(1), "SpatRaster"))) {
    stop("Supply one or more future presence raster stacks.", call. = FALSE)
  }
  names(models) <- if (is.null(names(models))) paste0("model_", seq_along(models)) else names(models)
  if (!is.null(dispersal_km_yr) &&
      (!is.numeric(dispersal_km_yr) || !length(dispersal_km_yr) ||
       any(!is.finite(dispersal_km_yr) | dispersal_km_yr < 0) || anyDuplicated(dispersal_km_yr))) {
    stop("Dispersal thresholds must be unique non-negative finite values.", call. = FALSE)
  }
  thresholds <- if (is.null(dispersal_km_yr)) list(empirical = NULL) else {
    stats::setNames(as.list(dispersal_km_yr), as.character(dispersal_km_yr))
  }
  runs <- lapply(models, function(future) {
    velocity <- biodiv_biotic_velocity(cur, future, dt_yr = dt_yr, distance = "kd_tree",
                                       keep_species_matrices = TRUE, n_threads = n_threads)
    lapply(thresholds, function(limit) {
      biodiv_biotic_refugia(velocity, disp_limit_km_yr = limit, n_threads = n_threads, ...)
    })
  })
  consensus <- lapply(seq_along(thresholds), function(i) {
    classes <- lapply(runs, function(model) model[[i]]$raster[["dominant_class"]])
    cells <- length(terra::values(classes[[1L]], mat = FALSE))
    count <- matrix(0L, cells, 5L)
    for (raster in classes) {
      code <- as.integer(terra::values(raster, mat = FALSE))
      valid <- which(!is.na(code))
      index <- cbind(valid, code[valid] + 1L)
      count[index] <- count[index] + 1L
    }
    key <- max.col(count, ties.method = "first")
    total <- rowSums(count)
    best <- count[cbind(seq_len(cells), key)]
    winner <- key - 1L
    winner[rowSums(count == best) != 1L] <- NA_integer_
    agreement <- rep(NA_real_, cells)
    agreement[total > 0L] <- best[total > 0L] / total[total > 0L]
    r_class <- terra::setValues(terra::rast(classes[[1L]]), winner)
    levels(r_class) <- levels(classes[[1L]])[[1L]]
    r_agreement <- terra::setValues(terra::rast(classes[[1L]]), agreement)
    names(r_class) <- "modal_class"
    names(r_agreement) <- "agreement"
    c(r_class, r_agreement)
  })
  names(consensus) <- names(thresholds)
  structure(list(models = runs, consensus = consensus, dispersal_km_yr = dispersal_km_yr),
            class = "biodiv_functional_refugia")
}
