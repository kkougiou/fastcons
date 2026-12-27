#' Minimum cumulative exposure and minimum exposure distance
#'
#' Both measures describe the same least-exposure path. Minimum exposure
#' distance is its geographic length in kilometres. The velocity divides
#' that length by elapsed years. The units of exposure depend on the climate
#' metric and whether standardisation is applied.
#'
#' @param cur,fut Aligned climate `SpatRaster` stacks.
#' @param ... Additional arguments to [biodiv_climate_velocity()].
#' @return An object of class `biodiv_vocc`. `biodiv_mce()` returns all exposure
#'   and path metrics. `biodiv_med()` returns distance, velocity and the
#'   no-analogue indicator for each requested direction.
#' @references
#' Dobrowski, S. Z. & Parks, S. A. (2016). Climate change velocity
#' underestimates climate change exposure in mountainous regions. *Nature
#' Communications*, 7(1), 12349. <https://doi.org/10.1038/ncomms12349>.
#' @export
biodiv_mce <- function(cur, fut, ...) {
  biodiv_climate_velocity(cur, fut, method = "mce", ...)
}

#' @rdname biodiv_mce
#' @export
biodiv_med <- function(cur, fut, ...) {
  result <- biodiv_mce(cur, fut, ...)
  keep <- grepl("(^|_)(path_dist_km|path_vel_km_yr|no_analogue)$", names(result$raster))
  result$raster <- result$raster[[which(keep)]]
  names(result$raster) <- sub("path_dist_km", "med_km", names(result$raster), fixed = TRUE)
  result$metadata$measure <- "minimum_exposure_distance"
  result
}

#' Climate velocity across aligned climate layers
#'
#' Uses an explicit horizon for gradient or distance-based climate velocity.
#' Multivariate analogue search uses the baseline spatial standard deviation
#' of each variable over complete baseline climate cells by default.
#'
#' @param cur,fut Aligned climate `SpatRaster` stacks.
#' @param elapsed_years Positive finite interval between the two time slices.
#' @param method Distance-based `"analogue"` velocity or `"gradient"`.
#' @param direction Analogue search direction.
#' @param ... Additional arguments to [biodiv_climate_velocity()].
#' @return A `biodiv_vocc` object with the no-analogue percentage
#'   also available as `no_analog_pct`.
#' @references
#' Loarie, S. R., Duffy, P. B., Hamilton, H., Asner, G. P., Field, C. B. &
#' Ackerly, D. D. (2009). The velocity of climate change. *Nature*, 462(7276),
#' 1052-1055. <https://doi.org/10.1038/nature08649>.
#'
#' Hamann, A., Roberts, D. R., Barber, Q. E., Carroll, C. & Nielsen, S. E.
#' (2015). Velocity of climate change algorithms for guiding conservation and
#' management. *Global Change Biology*, 21(2), 997-1004.
#' <https://doi.org/10.1111/gcb.12736>.
#'
#' Taheri, S., Naimi, B. & Araújo, M. B. (2024). climetrics: an R package to
#' quantify multiple dimensions of climate change. *Ecography*, 2024(8),
#' e07176. <https://doi.org/10.1111/ecog.07176>.
#' @export
biodiv_multidim_velocity <- function(cur, fut, elapsed_years,
                                     method = c("analogue", "gradient"),
                                     direction = c("forward", "backward", "both"), ...) {
  method <- match.arg(method)
  direction <- match.arg(direction)
  if (missing(elapsed_years)) stop("Supply `elapsed_years` explicitly.", call. = FALSE)
  if (!inherits(cur, "SpatRaster") || !inherits(fut, "SpatRaster") ||
      !identical(names(cur), names(fut))) {
    stop("Supply aligned climate stacks with the same variable names and order.", call. = FALSE)
  }
  result <- biodiv_climate_velocity(cur, fut, method = method, direction = direction,
                                   dt_yr = elapsed_years, metric = "euclidean", scale = TRUE, ...)
  result$no_analog_pct <- result$no_analogue_pct
  result
}
