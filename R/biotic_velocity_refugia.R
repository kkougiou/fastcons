# Staged drop-in exports for `fastcons 1.1.0`:
#   - `biodiv_biotic_velocity()` (mode = "pixel" [Carroll 2015 / Liu 2025] & "distribution" [enmSdmX-style])
#   - `biodiv_biotic_refugia()`  (Liu et al. 2025 in situ / stepping-stone / ex situ refugia + WE/PE/ED/EDGE2 weights)

# Internal helper: exact weighted empirical quantile (continuous linear interpolation on sorted values)
.fc_weighted_quantile <- function(x, w, probs, empirical_cdf = FALSE) {
  ok <- is.finite(x) & is.finite(w) & (w > 0)
  if (!any(ok)) return(rep(NA_real_, length(probs)))
  xv <- x[ok]; wv <- w[ok]
  ord <- order(xv)
  xv <- xv[ord]; wv <- wv[ord]
  tw <- sum(wv)
  if (!is.finite(tw) || tw <= 0) return(rep(NA_real_, length(probs)))
  # Midpoint cumulative probability (matches standard weighted empirical CDF, invariant to weight scaling)
  cw <- cumsum(wv)
  if (isTRUE(empirical_cdf)) {
    return(vapply(probs, function(probability) {
      target <- probability * tw
      index <- which(cw >= target)[1L]
      if (cw[index] == target && index < length(xv)) {
        return(0.5 * (xv[index] + xv[index + 1L]))
      }
      xv[index]
    }, numeric(1)))
  }
  p_mid <- (cw - 0.5 * wv) / tw
  if (length(xv) == 1L) return(rep(xv[1L], length(probs)))
  stats::approx(x = p_mid, y = xv, xout = probs, rule = 2L, ties = "ordered")$y
}

.fc_short_longitude <- function(delta) {
  arc <- (delta + 180.0) %% 360.0 - 180.0
  arc[which(arc == -180.0)] <- NA_real_
  arc
}

# Internal helper: spherical/planar centroid + pairwise geodesic distance & bearing
.fc_haversine_km <- function(lon1, lat1, lon2, lat2) {
  rad <- pi / 180.0
  dlat <- (lat2 - lat1) * rad
  dlon <- (lon2 - lon1) * rad
  a <- sin(0.5 * dlat)^2 + cos(lat1 * rad) * cos(lat2 * rad) * sin(0.5 * dlon)^2
  2.0 * 6371.0088 * asin(sqrt(pmin(1.0, pmax(0.0, a))))
}

.fc_bearing_deg <- function(x1, y1, x2, y2, is_lonlat) {
  if (!all(is.finite(c(x1, y1, x2, y2))) || (x1 == x2 && y1 == y2)) return(NA_real_)
  if (!is_lonlat) {
    b <- atan2(x2 - x1, y2 - y1) * 180.0 / pi
    return(if (b < 0) b + 360.0 else b)
  }
  rad <- pi / 180.0
  p1 <- y1 * rad; p2 <- y2 * rad; dl <- (x2 - x1) * rad
  yy <- sin(dl) * cos(p2)
  xx <- cos(p1) * sin(p2) - sin(p1) * cos(p2) * cos(dl)
  b <- atan2(yy, xx) * 180.0 / pi
  if (b < 0) b + 360.0 else b
}

.fc_weighted_centroid <- function(x, y, w, is_lonlat) {
  ok <- is.finite(x) & is.finite(y) & is.finite(w) & (w > 0)
  if (!any(ok)) return(c(NA_real_, NA_real_))
  xv <- x[ok]; yv <- y[ok]; wv <- w[ok]
  tw <- sum(wv)
  if (!is.finite(tw) || tw <= 0) return(c(NA_real_, NA_real_))
  if (!is_lonlat) {
    return(c(sum(xv * wv) / tw, sum(yv * wv) / tw))
  }
  rad <- pi / 180.0
  lon_r <- xv * rad; lat_r <- yv * rad
  cx <- sum(wv * cos(lat_r) * cos(lon_r))
  cy <- sum(wv * cos(lat_r) * sin(lon_r))
  cz <- sum(wv * sin(lat_r))
  hyp <- sqrt(cx * cx + cy * cy)
  if (hyp <= 32.0 * .Machine$double.eps * tw) return(c(NA_real_, NA_real_))
  c(atan2(cy, cx) * 180.0 / pi, atan2(cz, hyp) * 180.0 / pi)
}

.fc_match_biotic_taxa <- function(current, future) {
  valid_names <- function(x) {
    !is.null(x) && !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
  }
  if (!valid_names(current) || !valid_names(future) || !setequal(current, future)) {
    stop("Baseline and future stacks must have the same unique species names.", call. = FALSE)
  }
  match(current, future)
}

.fc_stream_binary_pair <- function(cur, fut) {
  species <- terra::nlyr(cur)
  cells <- terra::ncell(cur)
  stride <- ceiling(cells / 8)
  cur_columns <- fut_columns <- vector("list", species)
  valid <- rep(FALSE, cells)
  padding <- rep(FALSE, 8 * stride - cells)
  support <- matrix(0L, nrow = species, ncol = 3L)
  pack_column <- function(present) {
    if (4 * sum(present) <= stride) which(present) else packBits(c(present, padding), "raw")
  }
  for (i in seq_len(species)) {
    cur_layer <- terra::values(cur[[i]], mat = FALSE)
    fut_layer <- terra::values(fut[[i]], mat = FALSE)
    cur_observed <- is.finite(cur_layer)
    fut_observed <- is.finite(fut_layer)
    support[i, ] <- c(sum(cur_observed), sum(fut_observed), sum(cur_observed & fut_observed))
    valid <- valid | cur_observed | fut_observed
    cur_columns[[i]] <- pack_column(cur_observed & cur_layer > 0)
    fut_columns[[i]] <- pack_column(fut_observed & fut_layer > 0)
  }
  list(
    cur_bin = list(n_species = species, layout = "species_columns", columns = cur_columns),
    fut_bin = list(n_species = species, layout = "species_columns", columns = fut_columns),
    valid_mask = valid, support = support
  )
}

.fc_resolve_binary_pair <- function(cur, fut, regime = NULL, cur_scenario = NULL,
                                   fut_scenario = NULL, keep_species_matrices = TRUE) {
  if (inherits(cur, "SpatRaster")) {
    if (is.null(fut) || !inherits(fut, "SpatRaster")) {
      stop("When `cur` is a `SpatRaster`, `fut` must be an aligned `SpatRaster` with matching species layers.", call. = FALSE)
    }
    if (!terra::compareGeom(cur, fut, lyrs = FALSE, stopOnError = FALSE)) {
      stop("`cur` and `fut` must share identical raster geometry.", call. = FALSE)
    }
    if (terra::nlyr(cur) != terra::nlyr(fut)) {
      stop("`cur` and `fut` must have the same number of species layers.", call. = FALSE)
    }
    sp_names <- names(cur)
    fut <- fut[[.fc_match_biotic_taxa(sp_names, names(fut))]]
    if (!isTRUE(keep_species_matrices)) {
      pair <- .fc_stream_binary_pair(cur, fut)
      pair$species <- sp_names
      pair$r_tmpl <- cur[[1L]]
      return(pair)
    }
    m0 <- terra::values(cur, mat = TRUE)
    m1 <- terra::values(fut, mat = TRUE)
    cb <- matrix(NA_integer_, nrow = nrow(m0), ncol = ncol(m0))
    fb <- matrix(NA_integer_, nrow = nrow(m1), ncol = ncol(m1))
    ok0 <- is.finite(m0); ok1 <- is.finite(m1)
    cb[ok0] <- as.integer(m0[ok0] > 0)
    fb[ok1] <- as.integer(m1[ok1] > 0)
    colnames(cb) <- colnames(fb) <- sp_names
    return(list(cur_bin = cb, fut_bin = fb, species = sp_names, r_tmpl = cur[[1L]],
                valid_mask = rowSums(ok0 | ok1) > 0L,
                support = cbind(colSums(ok0), colSums(ok1), colSums(ok0 & ok1))))
  }

  # esm_cube / biodiv_slice path via fastbiodiv exported API (no :::)
  if (!requireNamespace("fastbiodiv", quietly = TRUE)) {
    stop("`fastbiodiv` is required to read `esm_cube` / `biodiv_slice` inputs.", call. = FALSE)
  }
  sl0 <- fastbiodiv::biodiv_as_cube(cur, regime = regime, scenario = cur_scenario)
  sl1 <- fastbiodiv::biodiv_as_cube(if (is.null(fut)) cur else fut, regime = regime, scenario = fut_scenario)
  future_species <- .fc_match_biotic_taxa(sl0$species, sl1$species)
  if (is.null(sl0$grid_meta$valid_cells) || is.null(sl1$grid_meta$valid_cells)) {
    stop("`esm_cube` / `biodiv_slice` requires spatial `grid_meta` with `valid_cells`.", call. = FALSE)
  }
  r_tmpl <- .fc_template_from_meta(sl0$grid_meta)
  future_template <- .fc_template_from_meta(sl1$grid_meta)
  if (!terra::compareGeom(r_tmpl, future_template, stopOnError = FALSE)) {
    stop("Baseline and future cube slices must share the same grid geometry.", call. = FALSE)
  }
  nc <- terra::ncell(r_tmpl)
  vc <- sl0$grid_meta$valid_cells
  vf <- sl1$grid_meta$valid_cells
  support <- cbind(rep(length(vc), length(future_species)), rep(length(vf), length(future_species)),
                   rep(length(intersect(vc, vf)), length(future_species)))
  valid_mask <- rep(FALSE, nc)
  valid_mask[union(vc, vf)] <- TRUE
  if (!isTRUE(keep_species_matrices)) {
    cb <- fastbiodiv::biodiv_as_bitmat(sl0)
    fb <- fastbiodiv::biodiv_as_bitmat(sl1)
    cb$cells <- as.integer(vc)
    fb$cells <- as.integer(vf)
    fb$species_order <- as.integer(future_species)
    return(list(cur_bin = cb, fut_bin = fb, species = sl0$species, r_tmpl = r_tmpl,
                valid_mask = valid_mask, support = support))
  }
  u0 <- fastbiodiv::biodiv_unpack(sl0)
  u1 <- fastbiodiv::biodiv_unpack(sl1, species = sl0$species)
  cb <- matrix(NA_integer_, nrow = nc, ncol = ncol(u0))
  fb <- matrix(NA_integer_, nrow = nc, ncol = ncol(u1))
  cb[vc, ] <- as.integer(u0 > 0)
  fb[vf, ] <- as.integer(u1 > 0)
  colnames(cb) <- colnames(fb) <- sl0$species
  list(cur_bin = cb, fut_bin = fb, species = sl0$species, r_tmpl = r_tmpl,
       valid_mask = valid_mask, support = support)
}

#' C++17 OpenMP Biotic Velocity (Pixel-Level Forward/Backward & Continuous Distribution Shifts)
#'
#' Quantifies species distributional velocity in two complementary modes:
#' - `mode = "pixel"` (Carroll et al., 2015; Liu et al., 2025): computes exact
#'   cell-level forward (current -> nearest future suitable cell) and backward
#'   (future -> nearest current occupied cell) velocity across single or
#'   multi-species binary rasters or `esm_cube` slices, supporting both
#'   unconstrained geodesic/Euclidean distance (`distance = "geodesic"`) and
#'   exact barrier-aware multi-source Dijkstra (`distance = "barrier"`).
#' - `mode = "distribution"` (`enmSdmX`-style): computes continuous
#'   suitability-weighted geographic centroid velocity and bearing, latitudinal
#'   and longitudinal quantile shifts, elevational centroid and quantile shifts
#'   (when `elevation` DEM is supplied), and inter-slice spatial similarity
#'   (Schoener's \eqn{D}, Warren's \eqn{I}, Pearson \eqn{r}) across two or more
#'   time slices without binary thresholding.
#'
#' @param cur For `mode = "pixel"`: baseline binary `SpatRaster` or `"esm_cube"`
#'   / `"biodiv_slice"`. For `mode = "distribution"`: multi-layer continuous
#'   suitability `SpatRaster` across time slices (or named `list` of multi-slice
#'   `SpatRaster`s, or single-slice baseline paired with `fut`).
#' @param fut Future binary `SpatRaster` (or second-slice suitability raster in
#'   2-slice `"distribution"` mode).
#' @param mode `"pixel"` (default) or `"distribution"`.
#' @param dt_yr Elapsed years between `cur` and `fut` (default `50`).
#' @param times Strictly increasing numeric vector of time stamps for
#'   `mode = "distribution"` (length matching number of slices).
#' @param distance Distance engine for `mode = "pixel"`: `"geodesic"` (exact
#'   anisotropic 2D EDT for projected grids or a spherical k-d tree for
#'   lon/lat), `"kd_tree"` for nearest occupied-cell search in either CRS,
#'   or `"barrier"` (exact multi-source 8-neighbour C++17 Dijkstra
#'   respecting sea/`NA`/barrier cells and optional `resistance`).
#' @param resistance Optional single-layer positive `SpatRaster` movement
#'   resistance for `distance = "barrier"` (`NA`/`<= 0` = impassable).
#'   Travel cost sums each step's physical length in km multiplied by its
#'   mean endpoint resistance. The engine selects the minimum-cost path within
#'   `max_dist_km` and divides its physical length by elapsed years for velocity.
#' @param barriers Optional single-layer `SpatRaster` (`> 0` = impassable hard
#'   barrier; forces `distance = "barrier"` if supplied).
#' @param max_dist_km Maximum reachable distance in km (default `Inf`).
#' @param elevation Optional aligned single-layer `SpatRaster` DEM for
#'   elevational centroid & quantile velocity in `mode = "distribution"`.
#' @param quants Quantile probabilities in `(0, 1)` for `mode = "distribution"`
#'   (default `c(0.05, 0.50, 0.95)`).
#' @param area_weight Logical; weight cells by geodesic cell area in
#'   `mode = "distribution"` (default `TRUE`).
#' @param regime,cur_scenario,fut_scenario Optional `esm_cube` selectors.
#' @param keep_species_matrices Logical; retain per-species pixel velocity
#'   matrices (`$species_velocities`) needed by [biodiv_biotic_refugia()]
#'   (default `FALSE`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return Object of class `"biodiv_biotic_velocity"`. In pixel mode, the
#'   species table gives observed support at both times and their intersection.
#'   Taxa without coverage at either time have indeterminate assessment.
#'   Barrier mode also reports mean cumulative resistance-weighted path cost.
#' @references
#' Carroll, C., Lawler, J. J., Roberts, D. R. & Hamann, A. (2015). Biotic and
#' climatic velocity identify contrasting areas of vulnerability to climate
#' change. *PLOS ONE*, 10(10), e0140486.
#' <https://doi.org/10.1371/journal.pone.0140486>.
#'
#' Liu, S., Han, Q., Zhang, P., Zhang, S., Wang, Y. & Jin, L. (2025). Biotic
#' Velocity Identifies Potential Climate Refugia Beyond Climate Velocity
#' Estimates. *Global Ecology and Biogeography*, 34(11), e70157.
#' <https://doi.org/10.1111/geb.70157>.
#'
#' Ordonez, A. & Williams, J. W. (2013). Climatic and biotic velocities for
#' woody taxa distributions over the last 16 000 years in eastern North
#' America. *Ecology Letters*, 16(6), 773-781.
#' <https://doi.org/10.1111/ele.12110>. (Distribution-level centroid and margin
#' biotic velocity.)
#'
#' Smith, A. B. (2026). *enmSdmX: Species Distribution Modeling and Ecological
#' Niche Modeling*. R package version 1.2.14.
#' <https://doi.org/10.32614/CRAN.package.enmSdmX>. (`bioticVelocity()`.)
#' @param only_shared_cells Restrict continuous distribution metrics to
#'   cells observed in both time slices. Reports shared support per pair.
#' @export
biodiv_biotic_velocity <- function(cur,
                                   fut = NULL,
                                   mode = c("pixel", "distribution"),
                                   dt_yr = 50,
                                   times = NULL,
                                   distance = c("geodesic", "barrier", "kd_tree"),
                                   resistance = NULL,
                                   barriers = NULL,
                                   max_dist_km = Inf,
                                   elevation = NULL,
                                   quants = c(0.05, 0.50, 0.95),
                                   area_weight = TRUE,
                                   regime = NULL,
                                   cur_scenario = NULL,
                                   fut_scenario = NULL,
                                   keep_species_matrices = FALSE,
                                   n_threads = 1L,
                                   only_shared_cells = TRUE) {
  mode <- match.arg(mode)
  distance <- match.arg(distance)
  nt <- .fc_resolve_threads(n_threads)

  if (mode == "pixel") {
    dt_yr <- as.numeric(dt_yr)
    if (!is.finite(dt_yr) || dt_yr <= 0) stop("`dt_yr` must be a positive finite number.", call. = FALSE)
    if (!is.numeric(max_dist_km) || length(max_dist_km) != 1L || is.na(max_dist_km) || max_dist_km <= 0) {
      stop("`max_dist_km` must be a single positive number (or Inf).", call. = FALSE)
    }

    inp <- .fc_resolve_binary_pair(cur, fut, regime = regime, cur_scenario = cur_scenario,
                                   fut_scenario = fut_scenario,
                                   keep_species_matrices = isTRUE(keep_species_matrices))
    r_tmpl <- inp$r_tmpl
    gs <- .fc_grid_metrics(r_tmpl, compute_area = FALSE, context = "`cur`")
    nc <- terra::ncell(r_tmpl)

    if (!is.null(barriers) || !is.null(resistance)) distance <- "barrier"
    dist_mode <- switch(distance, geodesic = 0L, barrier = 1L, kd_tree = 2L)

    res_v <- numeric(0)
    if (dist_mode == 1L) {
      .fc_check_planar_span(r_tmpl, "cur")
      if (!is.null(resistance)) {
        if (!inherits(resistance, "SpatRaster") || terra::nlyr(resistance) != 1L ||
            !terra::compareGeom(r_tmpl, resistance, lyrs = FALSE, stopOnError = FALSE)) {
          stop("`resistance` must be a single-layer `SpatRaster` aligned to `cur`.", call. = FALSE)
        }
        res_v <- as.numeric(terra::values(resistance, mat = FALSE))
      } else {
        res_v <- ifelse(inp$valid_mask, 1.0, NA_real_)
      }
      if (!is.null(barriers)) {
        if (!inherits(barriers, "SpatRaster") || terra::nlyr(barriers) != 1L ||
            !terra::compareGeom(r_tmpl, barriers, lyrs = FALSE, stopOnError = FALSE)) {
          stop("`barriers` must be a single-layer `SpatRaster` aligned to `cur`.", call. = FALSE)
        }
        bv <- as.numeric(terra::values(barriers, mat = FALSE))
        res_v[is.finite(bv) & bv > 0] <- NA_real_
      }
    }

    xy <- terra::xyFromCell(r_tmpl, seq_len(nc))
    x_in <- if (gs$is_lonlat) xy[, 1L] else xy[, 1L] * gs$linear_unit_m
    y_in <- if (gs$is_lonlat) xy[, 2L] else xy[, 2L] * gs$linear_unit_m
    support <- inp$support
    assessable <- support[, 1L] > 0L & support[, 2L] > 0L
    future_missing <- support[, 1L] - support[, 3L]

    res <- biotic_velocity_pixel_cpp(
      cur_bin = inp$cur_bin, fut_bin = inp$fut_bin,
      H = gs$H, W = gs$W, dx_row_m = gs$dx_row_m, dy_m = gs$dy_m,
      x_coord = x_in, y_coord = y_in, is_lonlat = gs$is_lonlat,
      dist_mode = dist_mode, res_grid = res_v,
      dt_yr = dt_yr,
      max_dist_km = if (is.finite(max_dist_km)) as.numeric(max_dist_km) else 1e9,
      keep_species_matrices = isTRUE(keep_species_matrices),
      n_threads = nt, assessable = assessable
    )
    extinct <- res$extinct_flag
    extinct[!assessable | (res$n_cur > 0L & res$n_fut == 0L & future_missing > 0L)] <- NA

    per_sp <- data.frame(
      species        = inp$species,
      n_cur          = res$n_cur,
      n_fut          = res$n_fut,
      n_persist      = res$n_persist,
      fwd_median_km_yr = res$fwd_median,
      fwd_mean_km_yr   = res$fwd_mean,
      fwd_finite_pct   = res$fwd_finite_pct,
      bwd_median_km_yr = res$bwd_median,
      bwd_mean_km_yr   = res$bwd_mean,
      bwd_finite_pct   = res$bwd_finite_pct,
      extinct_flag     = extinct,
      n_current_observed = support[, 1L],
      n_future_observed = support[, 2L],
      n_common_observed = support[, 3L],
      n_future_missing_on_current = future_missing,
      assessment_status = ifelse(assessable, "assessed", "indeterminate"),
      stringsAsFactors = FALSE
    )
    if (dist_mode == 1L) {
      per_sp$fwd_mean_resistance_km <- res$fwd_mean_resistance_km
      per_sp$bwd_mean_resistance_km <- res$bwd_mean_resistance_km
    }

    mk_r <- function(v, nm) {
      r <- terra::rast(r_tmpl); terra::values(r) <- as.numeric(v); names(r) <- nm; r
    }
    r_out <- c(
      mk_r(res$cell_fwd_med,  "fwd_vel_median"),
      mk_r(res$cell_fwd_mean, "fwd_vel_mean"),
      mk_r(res$cell_fwd_unr,  "fwd_unreachable_frac"),
      mk_r(res$cell_bwd_med,  "bwd_vel_median"),
      mk_r(res$cell_bwd_mean, "bwd_vel_mean"),
      mk_r(res$cell_bwd_unr,  "bwd_unreachable_frac"),
      mk_r(res$sr_cur,        "sr_cur"),
      mk_r(res$sr_fut,        "sr_fut")
    )

    sp_mats <- NULL
    if (isTRUE(keep_species_matrices)) {
      colnames(res$fwd_mat) <- colnames(res$bwd_mat) <- inp$species
      sp_mats <- list(
        cur_bin = inp$cur_bin, fut_bin = inp$fut_bin,
        fwd = res$fwd_mat, bwd = res$bwd_mat,
        species = inp$species, r_tmpl = r_tmpl, valid_mask = inp$valid_mask
      )
    }

    return(structure(list(
      mode               = "pixel",
      per_species        = per_sp,
      raster             = r_out,
      species_velocities = sp_mats,
      metadata           = list(
        mode = "pixel", distance = distance, dt_yr = dt_yr,
        max_dist_km = max_dist_km, n_species = length(inp$species),
        is_lonlat = gs$is_lonlat, cell_windows = res$cell_windows
      )
    ), class = "biodiv_biotic_velocity"))
  }

  # mode == "distribution" (continuous suitability multi-slice centroid, quantiles & elevation shifts)
  if (!is.numeric(quants) || length(quants) < 1L || any(!is.finite(quants) | quants <= 0 | quants >= 1)) {
    stop("`quants` must be finite probabilities strictly inside (0, 1).", call. = FALSE)
  }
  if (any(duplicated(quants))) {
    stop("`quants` must not contain duplicate probabilities.", call. = FALSE)
  }
  q_tags <- sprintf("q%02d", round(100 * quants))
  if (any(duplicated(q_tags))) {
    q_tags <- paste0("q", gsub("\\.", "p", formatC(100 * quants, format = "fg", digits = 6)))
    if (any(duplicated(q_tags))) {
      stop("`quants` values collide after formatting column tags; supply distinct probabilities.", call. = FALSE)
    }
  }

  # Normalize input to named list of multi-slice SpatRasters
  sp_list <- NULL
  if (inherits(cur, "SpatRaster")) {
    if (!is.null(fut)) {
      if (!inherits(fut, "SpatRaster") || !terra::compareGeom(cur, fut, lyrs = FALSE, stopOnError = FALSE)) {
        stop("`cur` and `fut` must be aligned `SpatRaster` objects.", call. = FALSE)
      }
      fut <- fut[[.fc_match_biotic_taxa(names(cur), names(fut))]]
      if (terra::nlyr(cur) == 1L && terra::nlyr(fut) == 1L) {
        sp_list <- list(species_1 = c(cur, fut))
        if (is.null(times)) times <- c(0, as.numeric(dt_yr))
      } else {
        if (terra::nlyr(cur) != terra::nlyr(fut)) stop("`cur` and `fut` layer counts must match.", call. = FALSE)
        nms <- names(cur)
        if (is.null(nms)) {
          nms <- paste0("sp_", seq_len(terra::nlyr(cur)))
        } else {
          if (any(is.na(nms) | !nzchar(trimws(nms)))) stop("Species layer names in `cur` must be non-empty.", call. = FALSE)
          if (any(duplicated(nms))) stop("Duplicate species names in `cur` are not allowed.", call. = FALSE)
        }
        sp_list <- stats::setNames(lapply(seq_len(terra::nlyr(cur)), function(k) c(cur[[k]], fut[[k]])), nms)
        if (is.null(times)) times <- c(0, as.numeric(dt_yr))
      }
    } else {
      if (terra::nlyr(cur) < 2L) stop("`cur` must contain >= 2 time slices in `mode = 'distribution'`.", call. = FALSE)
      sp_list <- list(species_1 = cur)
    }
  } else if (is.list(cur) && length(cur) >= 1L && all(vapply(cur, inherits, logical(1), "SpatRaster"))) {
    sp_list <- cur
    nms <- names(sp_list)
    if (is.null(nms)) {
      names(sp_list) <- paste0("sp_", seq_along(sp_list))
    } else {
      if (any(is.na(nms) | !nzchar(trimws(nms)))) stop("Species names in `cur` list must be non-empty.", call. = FALSE)
      if (any(duplicated(nms))) stop("Duplicate species names in `cur` list are not allowed.", call. = FALSE)
    }
  } else {
    stop("For `mode = 'distribution'`, supply a multi-slice `SpatRaster`, paired `cur`/`fut` `SpatRaster`s, or a list of `SpatRaster`s.",
         call. = FALSE)
  }

  r_tmpl <- sp_list[[1L]][[1L]]
  n_slices <- terra::nlyr(sp_list[[1L]])
  if (n_slices < 2L) {
    stop("Distribution velocity requires at least two aligned time slices.", call. = FALSE)
  }
  if (is.null(times)) times <- seq_len(n_slices) - 1.0
  times <- as.numeric(times)
  if (length(times) != n_slices || any(!is.finite(times)) || any(diff(times) <= 0)) {
    stop("`times` must be a strictly increasing finite numeric vector matching the number of time slices.", call. = FALSE)
  }

  gs <- .fc_grid_metrics(r_tmpl, compute_area = isTRUE(area_weight), context = "`cur`")
  nc <- terra::ncell(r_tmpl)
  xy <- terra::xyFromCell(r_tmpl, seq_len(nc))
  x_deg_or_m <- if (gs$is_lonlat) xy[, 1L] else xy[, 1L] * gs$linear_unit_m
  y_deg_or_m <- if (gs$is_lonlat) xy[, 2L] else xy[, 2L] * gs$linear_unit_m
  a_vec <- if (isTRUE(area_weight)) gs$area_km2 else rep(1.0, nc)

  elev_vec <- NULL
  if (!is.null(elevation)) {
    if (!inherits(elevation, "SpatRaster") || terra::nlyr(elevation) != 1L ||
        !terra::compareGeom(r_tmpl, elevation, lyrs = FALSE, stopOnError = FALSE)) {
      stop("`elevation` must be a single-layer `SpatRaster` aligned to `cur`.", call. = FALSE)
    }
    elev_vec <- as.numeric(terra::values(elevation, mat = FALSE))
  }

  all_rows <- list()
  row_i <- 0L
  sp_nms <- names(sp_list)
  for (sp_i in seq_along(sp_list)) {
    sp_nm <- sp_nms[[sp_i]]
    stk <- sp_list[[sp_i]]
    if (!terra::compareGeom(r_tmpl, stk[[1L]], lyrs = FALSE, stopOnError = FALSE) || terra::nlyr(stk) != n_slices) {
      stop(sprintf("Species raster '%s' geometry or slice count does not match first species.", sp_nm), call. = FALSE)
    }
    S_mat <- terra::values(stk, mat = TRUE)
    storage.mode(S_mat) <- "double"

    for (k in seq_len(n_slices - 1L)) {
      dt_k <- times[k + 1L] - times[k]
      s0 <- S_mat[, k]; s1 <- S_mat[, k + 1L]
      present_support <- is.finite(s0)
      future_support <- is.finite(s1)
      common_support <- present_support & future_support
      union_support <- present_support | future_support
      shared_fraction <- if (any(union_support)) sum(common_support) / sum(union_support) else NA_real_
      if (isTRUE(only_shared_cells)) {
        s0[!common_support] <- s1[!common_support] <- NA_real_
      }
      w0 <- ifelse(is.finite(s0) & s0 > 0, s0 * a_vec, 0.0)
      w1 <- ifelse(is.finite(s1) & s1 > 0, s1 * a_vec, 0.0)

      c0 <- .fc_weighted_centroid(x_deg_or_m, y_deg_or_m, w0, gs$is_lonlat)
      c1 <- .fc_weighted_centroid(x_deg_or_m, y_deg_or_m, w1, gs$is_lonlat)

      if (all(is.finite(c(c0, c1)))) {
        if (gs$is_lonlat) {
          dist_km <- .fc_haversine_km(c0[1L], c0[2L], c1[1L], c1[2L])
          ns_km <- sign(c1[2L] - c0[2L]) * .fc_haversine_km(c0[1L], c0[2L], c0[1L], c1[2L])
          mid_lat <- 0.5 * (c0[2L] + c1[2L])
          ew_km <- sign(.fc_short_longitude(c1[1L] - c0[1L])) *
            .fc_haversine_km(c0[1L], mid_lat, c1[1L], mid_lat)
        } else {
          dist_km <- sqrt((c1[1L] - c0[1L])^2 + (c1[2L] - c0[2L])^2) / 1000.0
          ns_km <- (c1[2L] - c0[2L]) / 1000.0
          ew_km <- (c1[1L] - c0[1L]) / 1000.0
        }
        c_vel <- dist_km / dt_k
        c_brg <- .fc_bearing_deg(c0[1L], c0[2L], c1[1L], c1[2L], gs$is_lonlat)
        ns_vel <- ns_km / dt_k
        ew_vel <- ew_km / dt_k
      } else {
        dist_km <- c_vel <- c_brg <- ns_km <- ew_km <- ns_vel <- ew_vel <- NA_real_
      }

      # Geographic N-S and E-W quantile shifts
      yq0 <- .fc_weighted_quantile(y_deg_or_m, w0, quants)
      yq1 <- .fc_weighted_quantile(y_deg_or_m, w1, quants)
      x_quantile <- x_deg_or_m
      if (gs$is_lonlat) {
        center_longitude <- .fc_weighted_centroid(x_deg_or_m, y_deg_or_m, w0 + w1, TRUE)[1L]
        x_quantile <- center_longitude + .fc_short_longitude(x_deg_or_m - center_longitude)
        if (any(is.na(x_quantile) & (w0 + w1 > 0))) x_quantile[] <- NA_real_
      }
      xq0 <- .fc_weighted_quantile(x_quantile, w0, quants)
      xq1 <- .fc_weighted_quantile(x_quantile, w1, quants)

      if (gs$is_lonlat) {
        ns_q_km <- ifelse(is.finite(yq0) & is.finite(yq1),
                          sign(yq1 - yq0) * .fc_haversine_km(c0[1L], yq0, c0[1L], yq1), NA_real_)
        mid_lat_q <- if (all(is.finite(c(c0[2L], c1[2L])))) 0.5 * (c0[2L] + c1[2L]) else 0.0
        ew_q_km <- ifelse(is.finite(xq0) & is.finite(xq1),
                          sign(.fc_short_longitude(xq1 - xq0)) *
                            .fc_haversine_km(xq0, mid_lat_q, xq1, mid_lat_q), NA_real_)
      } else {
        ns_q_km <- (yq1 - yq0) / 1000.0
        ew_q_km <- (xq1 - xq0) / 1000.0
      }

      # Spatial similarity (Schoener's D, Warren's I, Pearson r)
      ok_sim <- common_support
      sum0 <- sum(w0[ok_sim]); sum1 <- sum(w1[ok_sim])
      if (sum0 > 0 && sum1 > 0 && any(ok_sim)) {
        p0 <- w0[ok_sim] / sum0
        p1 <- w1[ok_sim] / sum1
        schoener_D <- 1.0 - 0.5 * sum(abs(p0 - p1))
        hell2 <- sum((sqrt(p0) - sqrt(p1))^2)
        warren_I <- 1.0 - 0.5 * hell2
        pearson_r <- if (sum(ok_sim) > 1L && stats::sd(s0[ok_sim]) > 0 && stats::sd(s1[ok_sim]) > 0) {
          stats::cor(s0[ok_sim], s1[ok_sim])
        } else NA_real_
      } else {
        schoener_D <- warren_I <- pearson_r <- NA_real_
      }

      row_list <- list(
        species          = sp_nm,
        time_from        = times[k],
        time_to          = times[k + 1L],
        dt               = dt_k,
        centroid_dist_km = dist_km,
        centroid_vel     = c_vel,
        centroid_bearing = c_brg,
        ns_shift_km      = ns_km,
        ns_vel           = ns_vel,
        ew_shift_km      = ew_km,
        ew_vel           = ew_vel,
        schoener_D       = schoener_D,
        warren_I         = warren_I,
        pearson_r        = pearson_r,
        prop_shared_not_na = shared_fraction
      )
      for (qi in seq_along(quants)) {
        row_list[[paste0("ns_", q_tags[qi], "_vel")]] <- ns_q_km[qi] / dt_k
        row_list[[paste0("ew_", q_tags[qi], "_vel")]] <- ew_q_km[qi] / dt_k
      }

      if (!is.null(elev_vec)) {
        ok_e0 <- is.finite(elev_vec) & w0 > 0
        ok_e1 <- is.finite(elev_vec) & w1 > 0
        e_from <- if (any(ok_e0)) sum(elev_vec[ok_e0] * w0[ok_e0]) / sum(w0[ok_e0]) else NA_real_
        e_to   <- if (any(ok_e1)) sum(elev_vec[ok_e1] * w1[ok_e1]) / sum(w1[ok_e1]) else NA_real_
        e_sh   <- e_to - e_from
        eq0 <- .fc_weighted_quantile(elev_vec, w0, quants, empirical_cdf = TRUE)
        eq1 <- .fc_weighted_quantile(elev_vec, w1, quants, empirical_cdf = TRUE)
        row_list$elev_centroid_from <- e_from
        row_list$elev_centroid_to   <- e_to
        row_list$elev_shift         <- e_sh
        row_list$elev_vel           <- e_sh / dt_k
        for (qi in seq_along(quants)) {
          row_list[[paste0("elev_", q_tags[qi], "_from")]] <- eq0[qi]
          row_list[[paste0("elev_", q_tags[qi], "_to")]] <- eq1[qi]
          row_list[[paste0("elev_", q_tags[qi], "_shift")]] <- eq1[qi] - eq0[qi]
          row_list[[paste0("elev_", q_tags[qi], "_vel")]]   <- (eq1[qi] - eq0[qi]) / dt_k
        }
      }

      row_i <- row_i + 1L
      all_rows[[row_i]] <- as.data.frame(row_list, stringsAsFactors = FALSE)
    }
  }

  sum_df <- do.call(rbind, all_rows)
  rownames(sum_df) <- NULL
  different <- which(sum_df$prop_shared_not_na < 1.0)
  if (length(different)) {
    warning(sprintf("Distribution NA masks differ in %d species-time comparison(s); minimum shared support is %.1f%%.",
                    length(different), 100.0 * min(sum_df$prop_shared_not_na[different])),
            call. = FALSE)
  }
  structure(list(
    mode        = "distribution",
    summary     = sum_df,
    per_species = sum_df,
    metadata    = list(
      mode = "distribution", times = times, quants = quants,
      area_weight = isTRUE(area_weight), has_elevation = !is.null(elevation),
      only_shared_cells = isTRUE(only_shared_cells),
      n_species = length(sp_list), is_lonlat = gs$is_lonlat
    )
  ), class = "biodiv_biotic_velocity")
}

#' @export
print.biodiv_biotic_velocity <- function(x, ...) {
  if (identical(x$mode, "pixel")) {
    cat(sprintf("<biodiv_biotic_velocity> mode='pixel' (%s) | %d species | median fwd=%.4f, bwd=%.4f km/yr\n",
                x$metadata$distance, x$metadata$n_species,
                stats::median(x$per_species$fwd_median_km_yr, na.rm = TRUE),
                stats::median(x$per_species$bwd_median_km_yr, na.rm = TRUE)))
  } else {
    cat(sprintf("<biodiv_biotic_velocity> mode='distribution' | %d species x %d intervals | median centroid vel=%.4f\n",
                x$metadata$n_species, length(x$metadata$times) - 1L,
                stats::median(x$summary$centroid_vel, na.rm = TRUE)))
  }
  invisible(x)
}

#' C++17 OpenMP Functional Climatic Refugia (*In Situ*, Stepping-Stone, *Ex Situ*)
#'
#' Classifies species-level and assemblage-level functional climatic refugia
#' following Liu et al. (2025) from forward and backward pixel biotic velocity:
#' - ***In situ***: local persistence (`cur == 1 & fut == 1`, \eqn{v_{\mathrm{fwd}} = 0})
#' - **Stepping-stone**: currently occupied cells lost in future yet within
#'   dispersal velocity limit of future habitat (`0 < v_fwd <= disp_limit`)
#' - ***Ex situ***: newly suitable future cells colonisable from current habitat
#'   (`0 < v_bwd <= disp_limit`)
#' - Plus exact tracking of `lost_isolated` (incl. extinct/barrier-trapped) and
#'   `uncolonizable_gain`, preserving exact weighted richness identities.
#'
#' Supports assemblage aggregation unweighted (`"equal"`) or weighted by
#' Weighted Endemism / Range-Size Rarity (`"we"`), Fair-Proportion Evolutionary
#' Distinctiveness (`"ed"`), Phylogenetic Endemism (`"pe"`), `EDGE2` (`"edge2"`),
#' or a custom species weight vector.
#'
#' @param x Either a `"biodiv_biotic_velocity"` object (`mode = "pixel"` with
#'   `keep_species_matrices = TRUE`) or baseline `cur` binary `SpatRaster` /
#'   `"esm_cube"`.
#' @param fut Future binary `SpatRaster` (when `x` is not a
#'   `"biodiv_biotic_velocity"` object).
#' @param disp_limit_km_yr Dispersal velocity cutoff in km/yr (positive scalar,
#'   named/length-`S` vector, or `NULL` to derive per-species empirical quantile
#'   `quantile_cutoff` over finite positive velocities).
#' @param quantile_cutoff Empirical quantile in `(0, 1]` used when
#'   `disp_limit_km_yr = NULL` (default `0.25`).
#' @param weights Species weighting rule: `"equal"`, `"we"`, `"ed"`, `"pe"`,
#'   `"edge2"`, or a positive finite numeric vector matching species.
#' @param tree Optional rooted `ape::phylo` phylogeny (required for `"ed"`,
#'   `"pe"`, `"edge2"`).
#' @param iucn_status Optional named character vector of IUCN Red List
#'   categories (used when `weights = "edge2"`).
#' @param dt_yr,distance,resistance,barriers,max_dist_km,regime,cur_scenario,fut_scenario
#'   Forwarded to [biodiv_biotic_velocity()] when `x` is raw presence input.
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return Object of class `"biodiv_biotic_refugia"` with `$raster`,
#'   `$per_species`, `$summary`, and `$metadata`.
#'   Positive occupancy with missing coverage in the other period is counted
#'   as indeterminate. The species table reports common support and future
#'   missingness on the current support.
#' @references
#' Liu, S., Han, Q., Zhang, P., Zhang, S., Wang, Y. & Jin, L. (2025). Biotic
#' Velocity Identifies Potential Climate Refugia Beyond Climate Velocity
#' Estimates. *Global Ecology and Biogeography*, 34(11), e70157.
#' <https://doi.org/10.1111/geb.70157>.
#' @export
biodiv_biotic_refugia <- function(x,
                                  fut = NULL,
                                  disp_limit_km_yr = NULL,
                                  quantile_cutoff = 0.25,
                                  weights = "equal",
                                  tree = NULL,
                                  iucn_status = NULL,
                                  dt_yr = 50,
                                  distance = c("geodesic", "barrier"),
                                  resistance = NULL,
                                  barriers = NULL,
                                  max_dist_km = Inf,
                                  regime = NULL,
                                  cur_scenario = NULL,
                                  fut_scenario = NULL,
                                  n_threads = 1L) {
  nt <- .fc_resolve_threads(n_threads)

  if (inherits(x, "biodiv_biotic_velocity")) {
    if (!identical(x$mode, "pixel") || is.null(x$species_velocities)) {
      stop("`x` must be a `biodiv_biotic_velocity` object created with `mode = 'pixel'` and `keep_species_matrices = TRUE`.",
           call. = FALSE)
    }
    bv <- x
  } else {
    bv <- biodiv_biotic_velocity(
      cur = x, fut = fut, mode = "pixel", dt_yr = dt_yr,
      distance = match.arg(distance), resistance = resistance, barriers = barriers,
      max_dist_km = max_dist_km, regime = regime, cur_scenario = cur_scenario,
      fut_scenario = fut_scenario, keep_species_matrices = TRUE, n_threads = nt
    )
  }

  sm <- bv$species_velocities
  sp_names <- sm$species
  S <- length(sp_names)

  # Resolve per-species dispersal velocity limit
  if (is.null(disp_limit_km_yr)) {
    if (!is.numeric(quantile_cutoff) || length(quantile_cutoff) != 1L ||
        !is.finite(quantile_cutoff) || quantile_cutoff <= 0 || quantile_cutoff > 1) {
      stop("`quantile_cutoff` must be a single finite probability in (0, 1].", call. = FALSE)
    }
    dl_vec <- vapply(seq_len(S), function(s) {
      vpos <- c(sm$fwd[, s], sm$bwd[, s])
      vpos <- vpos[is.finite(vpos) & vpos > 0]
      if (length(vpos) == 0L) 0.0 else as.numeric(stats::quantile(vpos, probs = quantile_cutoff, names = FALSE))
    }, numeric(1))
  } else if (is.numeric(disp_limit_km_yr) && length(disp_limit_km_yr) == 1L) {
    if (!is.finite(disp_limit_km_yr) || disp_limit_km_yr < 0) {
      stop("`disp_limit_km_yr` must be non-negative finite.", call. = FALSE)
    }
    dl_vec <- rep(as.numeric(disp_limit_km_yr), S)
  } else if (is.numeric(disp_limit_km_yr)) {
    if (!is.null(names(disp_limit_km_yr))) {
      miss <- setdiff(sp_names, names(disp_limit_km_yr))
      if (length(miss) > 0L) stop("`disp_limit_km_yr` missing species: ", paste(utils::head(miss, 5L), collapse = ", "), call. = FALSE)
      dl_vec <- as.numeric(disp_limit_km_yr[sp_names])
    } else if (length(disp_limit_km_yr) == S) {
      dl_vec <- as.numeric(disp_limit_km_yr)
    } else {
      stop(sprintf("`disp_limit_km_yr` must have length 1 or %d.", S), call. = FALSE)
    }
    if (any(!is.finite(dl_vec) | dl_vec < 0)) stop("All `disp_limit_km_yr` entries must be non-negative finite.", call. = FALSE)
  } else {
    stop("`disp_limit_km_yr` must be NULL or numeric.", call. = FALSE)
  }
  names(dl_vec) <- sp_names

  # Resolve species weights
  weight_mode <- "custom"
  if (is.character(weights) && length(weights) == 1L) {
    weight_mode <- match.arg(weights, c("equal", "we", "ed", "pe", "edge2"))
    n_cur_v <- bv$per_species$n_cur
    if (weight_mode == "equal") {
      w_vec <- rep(1.0, S)
    } else if (weight_mode == "we") {
      w_vec <- ifelse(n_cur_v > 0L, 1.0 / n_cur_v, 0.0)
    } else {
      if (is.null(tree) || !inherits(tree, "phylo")) {
        stop(sprintf("A rooted `ape::phylo` `tree` is required for `weights = '%s'`.", weight_mode), call. = FALSE)
      }
      miss_t <- setdiff(sp_names, tree$tip.label)
      if (length(miss_t) > 0L) {
        stop("Species missing from `tree`: ", paste(utils::head(miss_t, 5L), collapse = ", "), call. = FALSE)
      }
      if (weight_mode == "edge2") {
        if (is.null(iucn_status)) {
          stop("`iucn_status` (named character vector or data.frame with `species`, `category`) is required for `weights = 'edge2'`.",
               call. = FALSE)
        }
        if (is.data.frame(iucn_status)) {
          iucn_tbl <- iucn_status
        } else if (is.character(iucn_status) && !is.null(names(iucn_status))) {
          miss_i <- setdiff(sp_names, names(iucn_status))
          if (length(miss_i) > 0L) {
            stop("`iucn_status` missing species: ", paste(utils::head(miss_i, 5L), collapse = ", "), call. = FALSE)
          }
          iucn_tbl <- data.frame(
            species  = sp_names,
            category = unname(as.character(iucn_status[sp_names])),
            stringsAsFactors = FALSE
          )
        } else {
          stop("`iucn_status` must be a named character vector or a data.frame (`species`, `category`).", call. = FALSE)
        }
        ed_res <- biodiv_edge(
          full_tree = tree, iucn_table = iucn_tbl, method = "edge2",
          n_pext_draws = 1L, audit_pruned = FALSE
        )
        score_map <- stats::setNames(ed_res$species_table$EDGE2, ed_res$species_table$species)
        w_vec <- as.numeric(score_map[sp_names])
        if (any(!is.finite(w_vec) | w_vec < 0)) {
          stop("`biodiv_edge(..., method = 'edge2')` returned non-finite weights for focal species.", call. = FALSE)
        }
      } else {
        # Fair-proportion ED via exported biodiv_edge() or internal ED helper
        ed_map <- .fc_fair_proportion_ed(ape::keep.tip(tree, sp_names))
        ed_sp <- as.numeric(ed_map[sp_names])
        w_vec <- if (weight_mode == "ed") ed_sp else ifelse(n_cur_v > 0L, ed_sp / n_cur_v, 0.0)
      }
    }
  } else if (is.numeric(weights)) {
    if (!is.null(names(weights))) {
      miss <- setdiff(sp_names, names(weights))
      if (length(miss) > 0L) stop("`weights` missing species: ", paste(utils::head(miss, 5L), collapse = ", "), call. = FALSE)
      w_vec <- as.numeric(weights[sp_names])
    } else if (length(weights) == S) {
      w_vec <- as.numeric(weights)
    } else {
      stop(sprintf("Numeric `weights` must have length %d.", S), call. = FALSE)
    }
    if (any(!is.finite(w_vec) | w_vec < 0)) stop("All `weights` entries must be non-negative finite.", call. = FALSE)
  } else {
    stop("`weights` must be one of 'equal', 'we', 'ed', 'pe', 'edge2', or a numeric vector.", call. = FALSE)
  }
  names(w_vec) <- sp_names

  agg <- biotic_refugia_agg_cpp(
    cur_bin = sm$cur_bin, fut_bin = sm$fut_bin,
    fwd_vel = sm$fwd, bwd_vel = sm$bwd,
    disp_lim = dl_vec, sp_weights = w_vec,
    n_threads = nt
  )

  r_tmpl <- sm$r_tmpl
  vmask <- sm$valid_mask
  mk_r <- function(v, nm) {
    v_out <- as.numeric(v)
    v_out[!vmask] <- NA_real_
    r <- terra::rast(r_tmpl); terra::values(r) <- v_out; names(r) <- nm; r
  }
  r_dom <- terra::rast(r_tmpl)
  dom_v <- as.integer(agg$dominant_class)
  dom_v[!vmask] <- NA_integer_
  terra::values(r_dom) <- dom_v
  class_levels <- c("Unoccupied", "In_situ", "Stepping_stone", "Ex_situ", "Lost_isolated")
  if (any(agg$indeterminate > 0)) class_levels <- c(class_levels, "Indeterminate")
  levels(r_dom) <- data.frame(
    value = seq_along(class_levels) - 1L,
    class = class_levels,
    stringsAsFactors = FALSE
  )
  names(r_dom) <- "dominant_class"

  r_out <- c(
    mk_r(agg$in_situ,             "in_situ"),
    mk_r(agg$stepping_stone,      "stepping_stone"),
    mk_r(agg$ex_situ,             "ex_situ"),
    mk_r(agg$total_refugia,       "total_refugia"),
    mk_r(agg$lost_isolated,       "lost_isolated"),
    mk_r(agg$uncolonizable_gain,  "uncolonizable_gain"),
    mk_r(agg$in_situ_prop,        "in_situ_prop"),
    mk_r(agg$stepping_stone_prop, "stepping_stone_prop"),
    mk_r(agg$ex_situ_prop,        "ex_situ_prop"),
    r_dom
  )
  if (any(agg$indeterminate > 0)) {
    r_out <- c(r_out, mk_r(agg$indeterminate, "indeterminate"))
  }

  n_cur <- bv$per_species$n_cur
  n_fut <- bv$per_species$n_fut
  cur_observed <- colSums(!is.na(sm$cur_bin))
  fut_observed <- colSums(!is.na(sm$fut_bin))
  common_observed <- colSums(!is.na(sm$cur_bin) & !is.na(sm$fut_bin))
  assessable <- cur_observed > 0L & fut_observed > 0L
  lost <- agg$sp_lost_isolated
  lost[!assessable] <- NA_integer_
  per_sp <- data.frame(
    species            = sp_names,
    weight             = w_vec,
    disp_limit_km_yr   = dl_vec,
    n_cur              = n_cur,
    n_fut              = n_fut,
    in_situ            = agg$sp_in_situ,
    stepping_stone     = agg$sp_stepping_stone,
    ex_situ            = agg$sp_ex_situ,
    lost_isolated      = lost,
    uncolonizable_gain = agg$sp_uncolonizable,
    indeterminate      = agg$sp_indeterminate,
    n_current_observed = as.integer(cur_observed),
    n_future_observed  = as.integer(fut_observed),
    n_common_observed  = as.integer(common_observed),
    n_future_missing_on_current = as.integer(cur_observed - common_observed),
    assessment_status  = ifelse(assessable, "assessed", "indeterminate"),
    pct_in_situ        = ifelse(assessable & n_cur > 0L, 100.0 * agg$sp_in_situ / n_cur, NA_real_),
    pct_stepping_stone = ifelse(assessable & n_cur > 0L, 100.0 * agg$sp_stepping_stone / n_cur, NA_real_),
    pct_ex_situ        = ifelse(assessable & n_fut > 0L, 100.0 * agg$sp_ex_situ / n_fut, NA_real_),
    stringsAsFactors   = FALSE
  )

  sum_df <- data.frame(
    weight_mode          = weight_mode,
    n_species            = S,
    n_valid_cells        = sum(vmask),
    cells_in_situ        = sum(agg$in_situ[vmask] > 0, na.rm = TRUE),
    cells_stepping_stone = sum(agg$stepping_stone[vmask] > 0, na.rm = TRUE),
    cells_ex_situ        = sum(agg$ex_situ[vmask] > 0, na.rm = TRUE),
    cells_total_refugia  = sum(agg$total_refugia[vmask] > 0, na.rm = TRUE),
    mean_in_situ_score   = mean(agg$in_situ[vmask], na.rm = TRUE),
    mean_step_score      = mean(agg$stepping_stone[vmask], na.rm = TRUE),
    mean_ex_situ_score   = mean(agg$ex_situ[vmask], na.rm = TRUE),
    stringsAsFactors     = FALSE
  )

  structure(list(
    raster      = r_out,
    per_species = per_sp,
    summary     = sum_df,
    metadata    = list(
      weight_mode = weight_mode, quantile_cutoff = quantile_cutoff,
      distance = bv$metadata$distance, dt_yr = bv$metadata$dt_yr, n_species = S
    )
  ), class = "biodiv_biotic_refugia")
}

#' @export
print.biodiv_biotic_refugia <- function(x, ...) {
  s <- x$summary
  cat(sprintf("<biodiv_biotic_refugia> %d species (weights='%s') | refugia cells: in_situ=%d, stepping=%d, ex_situ=%d\n",
              s$n_species, s$weight_mode, s$cells_in_situ, s$cells_stepping_stone, s$cells_ex_situ))
  invisible(x)
}
