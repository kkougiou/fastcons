#' Polygon climate representativeness under climate change
#'
#' Uses the baseline climate centroid and covariance of each polygon to
#' evaluate current and future conditions on the common input grid. The
#' analogue cutoff is a percentile of baseline distances inside the polygon,
#' and the same cutoff classifies both periods.
#'
#' @param cur,fut Aligned climate `SpatRaster` stacks with corresponding
#'   layers in the same order.
#' @param polygons Reference polygons as `sf` or `SpatVector` with a CRS.
#' @param polygon_id Optional unique polygon names in input order.
#' @param th Baseline within-polygon distance percentile in (0, 1].
#' @param cov_mode Baseline covariance, diagonal `"shrinkage"`, or `"pca"`
#'   whitening. Covariance is estimated from baseline cells in every mode.
#' @param ridge Non-negative diagonal regularisation for the Cholesky modes.
#' @param pca_keep_var Minimum cumulative variance retained by PCA.
#' @param shrinkage Optional fraction in `[0, 1]` for diagonal target
#'   shrinkage. `NULL` uses the minimum fraction required for kappa 1000.
#' @param n_threads Number of OpenMP threads used to evaluate raster cells.
#' @return A list with aligned class and baseline/future distance rasters,
#'   a polygon summary and covariance diagnostics. Retention is the share
#'   of baseline analogue cells inside the polygon that remain analogues
#'   among cells observed in both periods.
#' @references
#' Mingarro, M. & Lobo, J. M. (2018). Environmental representativeness and the
#' role of emitter and recipient areas in the future trajectory of a protected
#' area under climate change. *Animal Biodiversity and Conservation*, 41(2),
#' 333-344. <https://doi.org/10.32800/abc.2018.41.0333>.
#'
#' Mingarro, M. & Lobo, J. M. (2021). Connecting protected areas in the Iberian
#' peninsula to facilitate climate change tracking. *Environmental
#' Conservation*, 48(3), 182-191. <https://doi.org/10.1017/S037689292100014X>.
#' @export
biodiv_climate_rep <- function(cur, fut, polygons, polygon_id = NULL, th = 0.95,
                               cov_mode = c("baseline", "shrinkage", "pca"),
                               ridge = 1e-8, pca_keep_var = 0.95,
                               shrinkage = NULL, n_threads = 1L) {
  cov_mode <- match.arg(cov_mode)
  .fc_validate_whitening(ridge, pca_keep_var, shrinkage)
  if (!inherits(cur, "SpatRaster") || !inherits(fut, "SpatRaster") ||
      !terra::compareGeom(cur, fut, lyrs = TRUE, stopOnError = FALSE)) {
    stop("`cur` and `fut` must be aligned climate SpatRaster stacks.", call. = FALSE)
  }
  if (!is.numeric(th) || length(th) != 1L || !is.finite(th) || th <= 0.0 || th > 1.0) {
    stop("`th` must be a scalar in (0, 1].", call. = FALSE)
  }
  if (inherits(polygons, "sf")) polygons <- terra::vect(polygons)
  if (!inherits(polygons, "SpatVector") || terra::geomtype(polygons) != "polygons" ||
      nrow(polygons) == 0L || !nzchar(terra::crs(polygons)) || !nzchar(terra::crs(cur))) {
    stop("Supply non-empty reference polygons and climate rasters with a defined CRS.", call. = FALSE)
  }
  n_polygon <- nrow(polygons)
  if (is.null(polygon_id)) polygon_id <- paste0("polygon_", seq_len(n_polygon))
  polygon_id <- as.character(polygon_id)
  if (length(polygon_id) != n_polygon || anyNA(polygon_id) ||
      any(!nzchar(polygon_id)) || anyDuplicated(polygon_id)) {
    stop("`polygon_id` must give a unique non-empty label per polygon.", call. = FALSE)
  }
  polygons <- terra::project(polygons, terra::crs(cur))
  extraction <- terra::extract(cur[[1L]], polygons, cells = TRUE, small = FALSE)
  polygon_cells <- split(extraction$cell, factor(extraction$ID, levels = seq_len(n_polygon)))
  present <- terra::values(cur, mat = TRUE)
  future <- terra::values(fut, mat = TRUE)
  if (!identical(names(cur), names(fut))) {
    stop("Climate layer names must match in order across both periods.", call. = FALSE)
  }
  nt <- .fc_resolve_threads(n_threads)
  classes <- present_distance <- future_distance <- vector("list", n_polygon)
  summaries <- diagnostics <- vector("list", n_polygon)
  codebook <- data.frame(id = 0:3, class = c("Non-analogue", "Stable", "Lost", "Novel"))
  for (i in seq_len(n_polygon)) {
    cells <- unique(polygon_cells[[i]])
    cells <- cells[!is.na(cells)]
    local <- present[cells, , drop = FALSE]
    keep <- rowSums(is.finite(local)) == ncol(present)
    if (sum(keep) < 2L) {
      stop(sprintf("Polygon '%s' has fewer than two complete baseline cells.", polygon_id[i]),
           call. = FALSE)
    }
    reference <- local[keep, , drop = FALSE]
    whitening <- .fc_cov_whitening(stats::cov(reference), cov_mode, ridge, pca_keep_var, shrinkage)
    center <- colMeans(reference)
    d0 <- climate_mahalanobis_cpp(present, center, whitening$transform, nt)
    d1 <- climate_mahalanobis_cpp(future, center, whitening$transform, nt)
    cutoff <- as.numeric(stats::quantile(d0[cells[keep]], probs = th, names = FALSE))
    common <- is.finite(d0) & is.finite(d1)
    present_analogue <- d0[common] <= cutoff
    future_analogue <- d1[common] <= cutoff
    change <- rep(NA_integer_, nrow(present))
    change[common] <- ifelse(present_analogue, ifelse(future_analogue, 1L, 2L),
                             ifelse(future_analogue, 3L, 0L))
    n_stable <- sum(change[cells] == 1L, na.rm = TRUE)
    n_lost <- sum(change[cells] == 2L, na.rm = TRUE)
    retention <- if (n_stable + n_lost > 0L) 100.0 * n_stable / (n_stable + n_lost) else NA_real_
    summaries[[i]] <- data.frame(polygon_id = polygon_id[i], retention_pct = retention,
                                 cond_cov = whitening$cond, n_cells_present = sum(is.finite(d0[cells])),
                                 n_cells_future = sum(is.finite(d1[cells])), cutoff = cutoff,
                                 n_stable = n_stable, n_lost = n_lost)
    diagnostics[[i]] <- list(center = center, kept_variables = names(cur),
                             dropped_variables = character(), whitening = whitening)
    classes[[i]] <- terra::setValues(terra::rast(cur[[1L]]), change)
    class_raster <- classes[[i]]
    levels(class_raster) <- codebook
    classes[[i]] <- class_raster
    present_distance[[i]] <- terra::setValues(terra::rast(cur[[1L]]), d0)
    future_distance[[i]] <- terra::setValues(terra::rast(cur[[1L]]), d1)
  }
  class_stack <- terra::rast(classes)
  present_stack <- terra::rast(present_distance)
  future_stack <- terra::rast(future_distance)
  names(class_stack) <- names(present_stack) <- names(future_stack) <- polygon_id
  structure(list(
    raster = class_stack, distance_present = present_stack, distance_future = future_stack,
    summary = do.call(rbind, summaries),
    metadata = list(cov_mode = cov_mode, percentile = th,
                    polygons = stats::setNames(diagnostics, polygon_id))
  ), class = "biodiv_climate_rep")
}
