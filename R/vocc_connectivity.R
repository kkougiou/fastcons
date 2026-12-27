# Internal helper: extract cell row widths (m) and row height (m) via unified C1 geometry module
.fc_grid_steps_m <- function(r, context = "SpatRaster") {
  .fc_grid_metrics(r, compute_area = FALSE, context = context)
}

# Internal helper: resolve source/target specifications to 1-based raster cell indices with CRS & geometry checks
.fc_resolve_cells <- function(spec, r_tmpl, arg_name = "sources") {
  if (is.null(spec)) return(integer(0))
  r1 <- r_tmpl[[1L]]
  r_crs <- terra::crs(r1)
  has_r_crs <- is.character(r_crs) && length(r_crs) == 1L && nzchar(trimws(r_crs))

  if (inherits(spec, "SpatRaster")) {
    if (!terra::compareGeom(r1, spec[[1L]], lyrs = FALSE, stopOnError = FALSE)) {
      stop(sprintf(
        "`%s` SpatRaster geometry (dimensions, extent, or CRS) does not match the target raster.",
        arg_name
      ), call. = FALSE)
    }
    v <- terra::values(spec[[1L]], mat = FALSE)
    return(which(!is.na(v) & v > 0))
  }
  if (inherits(spec, "sf") || inherits(spec, "sfc")) {
    if (has_r_crs) {
      s_crs <- sf::st_crs(spec)
      if (is.na(s_crs)) {
        stop(sprintf(
          "`%s` is an `sf`/`sfc` object with missing CRS; set CRS to align with the target raster.",
          arg_name
        ), call. = FALSE)
      }
      spec <- sf::st_transform(spec, r_crs)
    }
    sv <- terra::vect(spec)
    cs <- terra::cells(r1, sv)[, "cell"]
    return(sort(unique(as.integer(cs[is.finite(cs)]))))
  }
  if (inherits(spec, "SpatVector")) {
    if (has_r_crs) {
      s_crs <- terra::crs(spec)
      if (!nzchar(trimws(s_crs))) {
        stop(sprintf(
          "`%s` is a `SpatVector` with missing CRS; set CRS to align with the target raster.",
          arg_name
        ), call. = FALSE)
      }
      if (!isTRUE(tryCatch(terra::same.crs(s_crs, r_crs), error = function(e) FALSE))) {
        spec <- terra::project(spec, r_crs)
      }
    }
    cs <- terra::cells(r1, spec)[, "cell"]
    return(sort(unique(as.integer(cs[is.finite(cs)]))))
  }
  if (is.matrix(spec) || is.data.frame(spec)) {
    xy <- as.matrix(spec[, 1:2, drop = FALSE])
    cs <- terra::cellFromXY(r1, xy)
    return(sort(unique(as.integer(cs[is.finite(cs)]))))
  }
  if (!is.numeric(spec) || any(!is.finite(spec)) || any(spec != floor(spec))) {
    stop(sprintf("`%s` numeric cell indices must be finite integers without NAs.", arg_name), call. = FALSE)
  }
  nc_max <- terra::ncell(r1)
  if (any(spec < 1 | spec > nc_max)) {
    stop(sprintf("`%s` contains cell indices outside 1..%d.", arg_name, nc_max), call. = FALSE)
  }
  sort(unique(as.integer(spec)))
}

# Forward box and gradient entry point for exact compatibility.
.fc_forward_velocity <- function(cur,
                                    fut,
                                    method = c("gradient", "analogue"),
                                    dt_yr = 50,
                                    tol = NULL,
                                    min_grad_per_km = 1e-4,
                                    max_dist_km = Inf,
                                    n_threads = 1L) {
  method <- match.arg(method)
  if (!inherits(cur, "SpatRaster") || !inherits(fut, "SpatRaster")) {
    stop("`cur` and `fut` must be aligned `terra::SpatRaster` objects.", call. = FALSE)
  }
  if (!terra::compareGeom(cur, fut, lyrs = FALSE, stopOnError = FALSE)) {
    stop("`cur` and `fut` must share identical raster geometry.", call. = FALSE)
  }
  if (terra::nlyr(cur) != terra::nlyr(fut)) {
    stop("`cur` and `fut` must have the same number of layers.", call. = FALSE)
  }
  dt_yr <- as.numeric(dt_yr)
  if (!is.finite(dt_yr) || dt_yr <= 0) stop("`dt_yr` must be a positive finite number.", call. = FALSE)
  nt <- .fc_resolve_threads(n_threads)
  gs <- .fc_grid_steps_m(cur[[1L]], context = "`cur`")

  if (method == "gradient") {
    if (terra::nlyr(cur) > 1L) {
      warning("`method = 'gradient'` uses only the first layer of `cur` and `fut`.", call. = FALSE)
    }
    vc <- as.numeric(terra::values(cur[[1L]], mat = FALSE))
    vf <- as.numeric(terra::values(fut[[1L]], mat = FALSE))
    res <- vocc_gradient_cpp(
      cur_v = vc, fut_v = vf,
      H = gs$H, W = gs$W,
      dx_row_m = gs$dx_row_m, dy_m = gs$dy_m,
      dt_yr = dt_yr,
      min_grad_per_km = as.numeric(min_grad_per_km),
      n_threads = nt
    )
    r_vel <- terra::rast(cur[[1L]]); terra::values(r_vel) <- res$velocity_km_yr; names(r_vel) <- "velocity_km_yr"
    r_tr  <- terra::rast(cur[[1L]]); terra::values(r_tr)  <- res$temp_rate;      names(r_tr)  <- "temp_rate"
    r_sg  <- terra::rast(cur[[1L]]); terra::values(r_sg)  <- res$spat_grad;      names(r_sg)  <- "spat_grad"
    r_br  <- terra::rast(cur[[1L]]); terra::values(r_br)  <- res$bearing_deg;    names(r_br)  <- "bearing_deg"
    r_out <- c(r_vel, r_tr, r_sg, r_br)

    fv <- res$velocity_km_yr[is.finite(res$velocity_km_yr)]
    sum_df <- data.frame(
      method = "gradient",
      n_valid = length(fv),
      median_vel_km_yr = if (length(fv) > 0L) stats::median(fv) else NA_real_,
      mean_vel_km_yr   = if (length(fv) > 0L) mean(fv) else NA_real_,
      iqr_vel_km_yr    = if (length(fv) > 0L) stats::IQR(fv) else NA_real_,
      no_analogue_pct  = NA_real_,
      stringsAsFactors = FALSE
    )
    return(structure(list(
      raster = r_out, summary = sum_df, no_analogue_pct = NA_real_,
      metadata = list(method = "gradient", dt_yr = dt_yr, min_grad_per_km = min_grad_per_km)
    ), class = "biodiv_vocc"))
  }

  # Multivariate distance-based climate analogue velocity (dVoCC)
  D <- terra::nlyr(cur)
  cm <- terra::values(cur, mat = TRUE)
  fm <- terra::values(fut, mat = TRUE)
  storage.mode(cm) <- "double"
  storage.mode(fm) <- "double"

  # Restrict to cells valid in at least cur or fut for memory & speed
  ok_c <- .fc_complete_climate_rows(cm)
  ok_f <- .fc_complete_climate_rows(fm)
  keep <- which(ok_c | ok_f)
  if (length(keep) == 0L) stop("No valid climate cells found in `cur`/`fut`.", call. = FALSE)
  baseline_sd <- apply(cm[ok_c, , drop = FALSE], 2L, stats::sd)
  tol_v <- .fc_box_tolerance(tol, baseline_sd)
  xy <- terra::xyFromCell(cur[[1L]], keep)
  x_in <- if (gs$is_lonlat) xy[, 1L] else xy[, 1L] * gs$linear_unit_m
  y_in <- if (gs$is_lonlat) xy[, 2L] else xy[, 2L] * gs$linear_unit_m

  res <- vocc_analogue_cpp(
    cur_mat     = cm[keep, , drop = FALSE],
    fut_mat     = fm[keep, , drop = FALSE],
    x           = x_in,
    y           = y_in,
    tol         = tol_v,
    dt_yr       = dt_yr,
    is_lonlat   = gs$is_lonlat,
    max_dist_km = if (is.finite(max_dist_km)) as.numeric(max_dist_km) else 1e9,
    n_threads   = nt
  )

  nc_tot <- terra::ncell(cur[[1L]])
  mk_lyr <- function(v, nm) {
    full <- rep(NA_real_, nc_tot)
    full[keep] <- as.numeric(v)
    r <- terra::rast(cur[[1L]]); terra::values(r) <- full; names(r) <- nm; r
  }
  r_out <- c(
    mk_lyr(res$velocity_km_yr, "velocity_km_yr"),
    mk_lyr(res$dist_km,        "dist_km"),
    mk_lyr(res$bearing_deg,    "bearing_deg"),
    mk_lyr(as.integer(res$no_analogue), "no_analogue")
  )

  n_cur_valid <- sum(ok_c)
  n_no_an <- sum(res$no_analogue %in% TRUE)
  na_pct <- if (n_cur_valid > 0L) 100.0 * n_no_an / n_cur_valid else NA_real_
  fv <- res$velocity_km_yr[is.finite(res$velocity_km_yr)]
  sum_df <- data.frame(
    method = "analogue",
    n_valid = n_cur_valid,
    median_vel_km_yr = if (length(fv) > 0L) stats::median(fv) else NA_real_,
    mean_vel_km_yr   = if (length(fv) > 0L) mean(fv) else NA_real_,
    iqr_vel_km_yr    = if (length(fv) > 0L) stats::IQR(fv) else NA_real_,
    no_analogue_pct  = na_pct,
    stringsAsFactors = FALSE
  )

  structure(list(
    raster          = r_out,
    summary         = sum_df,
    no_analogue_pct = na_pct,
    metadata        = list(method = "analogue", dt_yr = dt_yr, tol = tol_v,
                           max_dist_km = max_dist_km, n_vars = D)
  ), class = "biodiv_vocc")
}

#' @export
print.biodiv_vocc <- function(x, ...) {
  s <- x$summary
  cat(sprintf("<biodiv_vocc> method='%s' | n=%d cells | median=%.4f km/yr (IQR=%.4f)\n",
              s$method, s$n_valid, s$median_vel_km_yr, s$iqr_vel_km_yr))
  if (is.finite(s$no_analogue_pct)) {
    cat(sprintf("  No-analogue fraction: %.2f%%\n", s$no_analogue_pct))
  }
  invisible(x)
}

#' @export
summary.biodiv_vocc <- function(object, ...) {
  object$summary
}

#' Convert Habitat Suitability to Landscape Movement Resistance
#'
#' Transforms a habitat suitability `terra::SpatRaster` into a strictly positive
#' landscape movement resistance surface using Keeley et al. (2016) negative
#' exponential curves (`expm1(-c * H) / expm1(-c)` with exact linear limit `H`
#' for `|c| < 1e-8`), linear inversion, power scaling, or binary thresholding,
#' with optional soft (finite) and hard (`NA`) barriers.
#'
#' @details
#' - Suitability values must fall inside `[0, scale]` (within `1e-6` tolerance);
#'   unscaled `[0, 1000]` projections raise an error unless `scale = 1000` is
#'   passed explicitly.
#' - `NA` cells in `suitability` always remain `NA`.
#' - When multiple barrier rasters are supplied (via a `list`), finite soft
#'   barriers are applied first (using `pmax` on overlapping soft barriers) and
#'   hard `NA` barriers are applied last so hard barriers always take strict
#'   precedence.
#'
#' @param suitability Single-layer `terra::SpatRaster` of habitat suitability on
#'   `[0, scale]`.
#' @param method Transformation curve: `"keeley"` (default; Keeley et al. 2016
#'   negative exponential), `"linear"`, `"power"`, or `"threshold"`.
#' @param c Shape parameter for `method = "keeley"` (default `8`; larger
#'   positive values keep resistance low across moderate suitability, while
#'   `c -> 0` converges smoothly to `"linear"`).
#' @param power Positive exponent for `method = "power"` (default `2`).
#' @param threshold Suitability threshold on `[0, scale]` for
#'   `method = "threshold"` (default `0.5 * scale`, or `0.5` when `scale = 1`).
#' @param min_res Strictly positive minimum resistance at maximum suitability
#'   (`H = 1`, default `1`).
#' @param max_res Strictly positive maximum resistance at zero suitability
#'   (`H = 0`, must satisfy `0 < min_res < max_res`, default `100`).
#' @param scale Positive numeric upper bound of `suitability` (default `1`; use
#'   `1000` for integer-scaled `[0, 1000]` SDM/ESM projections).
#' @param barriers Optional single-layer `terra::SpatRaster` (cells `> 0` mark
#'   barriers) or `list` of aligned barrier `SpatRaster`s (checked strictly with
#'   `terra::compareGeom()`).
#' @param barrier_resistance Resistance assigned to barrier cells: `NA_real_`
#'   (default; impassable hard barrier) or positive finite numeric value (soft
#'   barrier). Recycled or matched 1-to-1 when `barriers` is a list.
#'
#' @return A single-layer `terra::SpatRaster` named `"resistance"` with
#'   `esmverse_meta` recorded metadata attached.
#' @references
#' Keeley, A. T. H., Beier, P. & Gagnon, J. W. (2016). Estimating landscape
#' resistance from habitat suitability: effects of data source and
#' nonlinearities. *Landscape Ecology*, 31(9), 2151-2162.
#' <https://doi.org/10.1007/s10980-016-0387-5>.
#' @examples
#' r <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5000,
#'                  ymin = 0, ymax = 5000, crs = "EPSG:3035")
#' terra::values(r) <- seq(0.1, 0.9, length.out = 25)
#' res <- biodiv_suitability_to_resistance(r, method = "keeley", c = 8)
#' terra::minmax(res)
#' @export
biodiv_suitability_to_resistance <- function(suitability,
                                             method = c("keeley", "linear", "power", "threshold"),
                                             c = 8,
                                             power = 2,
                                             threshold = 0.5,
                                             min_res = 1,
                                             max_res = 100,
                                             scale = 1,
                                             barriers = NULL,
                                             barrier_resistance = NA_real_) {
  if (!inherits(suitability, "SpatRaster") || terra::nlyr(suitability) != 1L) {
    stop("`suitability` must be a single-layer `terra::SpatRaster`.", call. = FALSE)
  }
  method <- match.arg(method)
  if (!is.numeric(min_res) || length(min_res) != 1L || !is.finite(min_res) || min_res <= 0) {
    stop("`min_res` must be a single strictly positive finite number.", call. = FALSE)
  }
  if (!is.numeric(max_res) || length(max_res) != 1L || !is.finite(max_res) || max_res <= min_res) {
    stop("`max_res` must be a single finite number strictly greater than `min_res` (`0 < min_res < max_res`).",
         call. = FALSE)
  }
  if (!is.numeric(scale) || length(scale) != 1L || !is.finite(scale) || scale <= 0) {
    stop("`scale` must be a single strictly positive finite number.", call. = FALSE)
  }
  if (!is.numeric(c) || length(c) != 1L || !is.finite(c)) {
    stop("`c` must be a single finite number.", call. = FALSE)
  }
  if (!is.numeric(power) || length(power) != 1L || !is.finite(power) || power <= 0) {
    stop("`power` must be a single strictly positive finite number.", call. = FALSE)
  }
  if (!is.numeric(threshold) || length(threshold) != 1L || !is.finite(threshold) ||
      threshold < 0 || threshold > scale) {
    stop("`threshold` must be a single finite number inside [0, scale].", call. = FALSE)
  }

  sv <- as.numeric(terra::values(suitability, mat = FALSE))
  fin <- is.finite(sv)
  if (any(fin)) {
    mn <- min(sv[fin])
    mx <- max(sv[fin])
    if (mn < -1e-6 || mx > scale + 1e-6) {
      hint <- if (mx > 1.0001 && scale == 1) " Pass `scale = 1000` for [0, 1000] projections." else ""
      stop(sprintf(
        "Finite `suitability` values ([%.4g, %.4g]) lie outside [0, scale] (scale = %.4g).%s",
        mn, mx, scale, hint
      ), call. = FALSE)
    }
  }

  H <- rep(NA_real_, length(sv))
  H[fin] <- pmin(1.0, pmax(0.0, sv[fin] / scale))

  rv <- rep(NA_real_, length(sv))
  if (any(fin)) {
    hf <- H[fin]
    rv[fin] <- switch(method,
      keeley = {
        f_h <- if (abs(c) < 1e-8) hf else (expm1(-c * hf) / expm1(-c))
        max_res - (max_res - min_res) * f_h
      },
      linear = min_res + (max_res - min_res) * (1.0 - hf),
      power  = min_res + (max_res - min_res) * ((1.0 - hf)^power),
      threshold = ifelse(sv[fin] >= threshold, min_res, max_res)
    )
  }

  # Optional barriers: validate geometry strictly; apply soft finite barriers first, hard NA barriers last (Audit G8)
  if (!is.null(barriers)) {
    b_list <- if (inherits(barriers, "SpatRaster")) list(barriers) else if (is.list(barriers)) barriers else {
      stop("`barriers` must be NULL, a `SpatRaster`, or a list of `SpatRaster` objects.", call. = FALSE)
    }
    nb <- length(b_list)
    if (nb == 0L) stop("`barriers` list must not be empty.", call. = FALSE)
    if (length(barrier_resistance) == 1L) {
      br_vec <- rep(as.numeric(barrier_resistance), nb)
    } else if (length(barrier_resistance) == nb) {
      br_vec <- as.numeric(barrier_resistance)
    } else {
      stop("`barrier_resistance` must have length 1 or match `length(barriers)`.", call. = FALSE)
    }
    for (k in seq_len(nb)) {
      if (!is.na(br_vec[k]) && (!is.finite(br_vec[k]) || br_vec[k] <= 0)) {
        stop("Each `barrier_resistance` entry must be NA_real_ (hard barrier) or a positive finite number.", call. = FALSE)
      }
      if (!inherits(b_list[[k]], "SpatRaster") || terra::nlyr(b_list[[k]]) != 1L) {
        stop("Every element of `barriers` must be a single-layer `terra::SpatRaster`.", call. = FALSE)
      }
      tryCatch(
        terra::compareGeom(suitability, b_list[[k]], stopOnError = TRUE),
        error = function(e) {
          stop("Barrier raster geometry does not match `suitability`: ", conditionMessage(e), call. = FALSE)
        }
      )
    }

    # Pass 1: soft finite barriers (applied only on finite suitability cells)
    soft_idx <- which(!is.na(br_vec))
    if (length(soft_idx) > 0L) {
      soft_accum <- rep(NA_real_, length(rv))
      for (k in soft_idx) {
        bv <- as.numeric(terra::values(b_list[[k]], mat = FALSE))
        hit <- fin & is.finite(bv) & (bv > 0)
        if (any(hit)) {
          soft_accum[hit] <- ifelse(is.na(soft_accum[hit]), br_vec[k], pmax(soft_accum[hit], br_vec[k]))
        }
      }
      has_soft <- !is.na(soft_accum)
      rv[has_soft] <- soft_accum[has_soft]
    }
    # Pass 2: hard NA barriers strictly override all finite values
    hard_idx <- which(is.na(br_vec))
    for (k in hard_idx) {
      bv <- as.numeric(terra::values(b_list[[k]], mat = FALSE))
      hit <- is.finite(bv) & (bv > 0)
      rv[hit] <- NA_real_
    }
  }

  r_out <- terra::rast(suitability)
  terra::values(r_out) <- rv
  names(r_out) <- "resistance"
  .fc_attach_meta(
    r_out,
    function_name = "biodiv_suitability_to_resistance",
    n_threads     = 1L,
    parity_ref    = "Keeley2016",
    extra         = list(method = method, c = c, min_res = min_res, max_res = max_res, scale = scale)
  )
}

#' C++17 OpenMP Landscape Connectivity (`IIC`/`PC`/`dPC`, LCP, Circuit Theory & Omniscape)
#'
#' Computes landscape connectivity across three engines:
#' - `method = "patch_lcp"` (default; `v1.0.x` bit-identical): Pascual-Hortal &
#'   Saura (2006) Integral Index of Connectivity (`IIC`), Saura &
#'   Pascual-Hortal (2007) Probability of Connectivity (`PC`) and leave-one-out
#'   patch importance (`dPC`), Saura & Rubio (2010) `dPC` partitioning
#'   (`dPCintra`, `dPCflux`, `dPCconnector`), and optional 8-neighbour
#'   binary-heap Dijkstra least-cost corridors between `sources` and `targets`.
#' - `method = "circuit"`: Pure-C++17 OpenMP electrical circuit theory
#'   (McRae et al., 2008) using Union-Find component screening and bit-deterministic
#'   Dirichlet-grounded Jacobi-PCG (`1T == 2T == 4T`) to compute pairwise or
#'   source-to-target effective resistance (`R_eff`) and Circuitscape node
#'   current density (`0.5 * (sum |I_ij| + |I_ext|)`).
#' - `method = "omniscape"`: Exact `Omniscape.jl`-polarity moving-window
#'   omnidirectional current (Landau et al., 2021) grounding each target pixel
#'   (or odd `block_size x block_size` target block) and injecting current from
#'   all active sources within circular `radius_cells`, with optional uniform-
#'   resistance `flow_potential` and `norm_current = cum_current / flow_potential`.
#'
#' @details
#' **Conductance units and grid step lengths (`method = "circuit"` / `"omniscape"`):**
#' Edge conductance is \eqn{g_{ij} = 2 / (d_{ij} (R_i + R_j))}, where
#' \eqn{d_{ij}} is the step length in metres (horizontal `dx_row_m`, vertical
#' `dy_m`, diagonal \eqn{\sqrt{\bar{dx}^2 + dy^2}}). On projected grids with
#' valid linear units, `dx_row_m` and `dy_m` are exact planar grid-unit metres
#' (`res * linearUnits`). On geographic longitude/latitude grids, step lengths
#' use spherical-degree approximations (`dy_m = res_y * 111320` m and
#' `dx_row_m = res_x * 111320 * max(0.05, cos(lat))` m), clamping `cos(lat)` at
#' `0.05` near the poles (above ~87.1 degrees latitude); reproject to a
#' suitable equal-area or metric CRS when exact metric grid distances are
#' required. Effective resistance is therefore in resistance \eqn{\times} metre
#' units (consistent with Dijkstra corridor costs in metres, distinct from
#' `Circuitscape.jl` unit-cell graph conventions).
#'
#' **Convergence diagnostics:** Whenever any linear solve in `method = "circuit"`
#' or `method = "omniscape"` fails to satisfy `tol` within `max_iter`, a
#' `warning()` is emitted reporting the number of non-converged solves and the
#' maximum relative Kirchhoff residual (`$circuit$all_converged = FALSE`).
#' Extreme finite resistance or soft-barrier contrasts (`>= 1e9`) can prevent
#' Jacobi-PCG convergence; represent truly impassable barriers as `NA` or keep
#' finite soft-barrier contrasts below `1e9`.
#'
#' @param habitat Optional single-layer binary `terra::SpatRaster` (`1` = habitat,
#'   `0`/`NA` = matrix) for patch-network `IIC`/`PC`/`dPC` analysis. Set `NULL`
#'   when computing standalone corridors, circuit solves, or Omniscape current.
#' @param resistance Optional positive `terra::SpatRaster` of landscape movement
#'   resistance (`NA` or `<= 0` = impassable barrier). Required for
#'   `method = "omniscape"` and recommended for `method = "circuit"`.
#' @param disp_dist_m Characteristic dispersal distance in metres (or resistance-
#'   weighted cost units when `resistance` is supplied) corresponding to 50%
#'   direct dispersal probability \eqn{p_{ij} = \exp(-\alpha d_{ij})} and
#'   topological link threshold for `IIC` (default `2000`).
#' @param sources,targets Optional source and target locations (1-based cell
#'   indices, 2-column coordinate matrices, `sf` / `SpatVector`, or binary
#'   `SpatRaster`). For `method = "circuit"`, supply `sources` (pairwise mode if
#'   `targets = NULL`, or source-to-target mode when `targets` is given); any
#'   source/target landing on an `NA` or `<= 0` barrier raises an error.
#' @param directions Adjacency rule: `8L` (Queen, default) or `4L` (Rook).
#' @param total_landscape_area Optional total study landscape area \eqn{A_L}
#'   (\eqn{\mathrm{km}^2}) used as denominator of `IIC` and `PC`.
#' @param n_threads Integer OpenMP threads (default `1L`). All circuit and
#'   Omniscape solves are bit-deterministic across `1T == 2T == 4T`.
#' @param method Connectivity engine: `"patch_lcp"` (default), `"circuit"`, or
#'   `"omniscape"`.
#' @param radius_cells Positive integer moving-window radius in cells for
#'   `method = "omniscape"`.
#' @param block_size Positive **odd** integer target-block aggregation width for
#'   `method = "omniscape"` (default `1L`; even values raise an error).
#' @param source_strength Optional single-layer `terra::SpatRaster` of source
#'   strengths aligned strictly to `resistance` for `method = "omniscape"`. If
#'   `NULL`, defaults to `1 / resistance` on passable cells.
#' @param source_threshold Numeric threshold above which cells act as active
#'   sources in `method = "omniscape"` (default `0`).
#' @param tol Positive relative convergence tolerance for Jacobi-PCG and
#'   Kirchhoff current-conservation residual (default `1e-8`).
#' @param max_iter Maximum Jacobi-PCG iterations per linear solve (default
#'   `10000L`).
#' @param compute_null Logical; when `TRUE` in `method = "omniscape"`, runs a
#'   matching uniform-resistance pass (`R = 1` on passable cells) to compute
#'   `flow_potential` and `norm_current = current / flow_potential` (default
#'   `FALSE`).
#' @param max_solves Safety cap on total circuit/Omniscape linear solves
#'   (default `50000L`) preventing runaway wall time on huge unblocked grids.
#' @param circuit_solver For circuit calculations, `"superposition_ic0"`
#'   shares grounded solutions within each connected component.
#'   `"pairwise_jacobi"` uses the pairwise solver.
#'
#' @return An object of class `"biodiv_connectivity"` with `$IIC`, `$PC`,
#'   `$n_patches`, `$patches`, `$dist_mat`, `$patch_raster`, `$dpc_raster`,
#'   `$corridor`, `$circuit`, `$current`, `$resistance`, and `$metadata`, with
#'   `esmverse_meta_v1` recorded metadata attached.
#' @references
#' Pascual-Hortal, L. & Saura, S. (2006). Comparison and development of new
#' graph-based landscape connectivity indices: towards the priorization of
#' habitat patches and corridors for conservation. *Landscape Ecology*, 21(7),
#' 959-967. <https://doi.org/10.1007/s10980-006-0013-z>. (IIC.)
#'
#' Saura, S. & Pascual-Hortal, L. (2007). A new habitat availability index to
#' integrate connectivity in landscape conservation planning: Comparison with
#' existing indices and application to a case study. *Landscape and Urban
#' Planning*, 83(2-3), 91-103.
#' <https://doi.org/10.1016/j.landurbplan.2007.03.005>. (PC and leave-one-out
#' dPC.)
#'
#' Saura, S. & Rubio, L. (2010). A common currency for the different ways in
#' which patches and links can contribute to habitat availability and
#' connectivity in the landscape. *Ecography*, 33(3), 523-537.
#' <https://doi.org/10.1111/j.1600-0587.2009.05760.x>. (dPC partitioning into
#' dPCintra, dPCflux, and dPCconnector.)
#'
#' Dijkstra, E. W. (1959). A note on two problems in connexion with graphs.
#' *Numerische Mathematik*, 1(1), 269-271.
#' <https://doi.org/10.1007/BF01386390>.
#'
#' van Etten, J. (2017). R package gdistance: Distances and routes on
#' geographical grids. *Journal of Statistical Software*, 76(13), 1-21.
#' <https://doi.org/10.18637/jss.v076.i13>. (Conceptual reference for
#' 8-neighbour grid cost-distance corridors.)
#'
#' McRae, B. H., Dickson, B. G., Keitt, T. H. & Shah, V. B. (2008). Using
#' circuit theory to model connectivity in ecology, evolution, and conservation.
#' *Ecology*, 89(10), 2712-2724. <https://doi.org/10.1890/07-1861.1>.
#'
#' Anantharaman, R., Hall, K. R., Shah, V. B. & Edelman, A. S. (2020).
#' Circuitscape in Julia: High Performance Connectivity Modelling to Support
#' Conservation Decisions. *JuliaCon Proceedings*, 1(1), 58.
#' <https://doi.org/10.21105/jcon.00058>. (Software reference for
#' circuit-theory landscape connectivity.)
#'
#' Landau, V., Shah, V., Anantharaman, R. & Hall, K. (2021).
#' Omniscape.jl: Software to compute omnidirectional landscape connectivity.
#' *Journal of Open Source Software*, 6(57), 2829.
#' <https://doi.org/10.21105/joss.02829>.
#' @examples
#' r_hab <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 6000,
#'                      ymin = 0, ymax = 6000, crs = "EPSG:3035")
#' terra::values(r_hab) <- c(1, 1, 0, 0, 0, 0,
#'                           1, 0, 0, 0, 0, 0,
#'                           0, 0, 0, 0, 0, 0,
#'                           0, 0, 0, 0, 1, 1,
#'                           0, 0, 0, 0, 1, 1,
#'                           0, 0, 0, 0, 0, 0)
#' r_res <- terra::rast(r_hab)
#' terra::values(r_res) <- 1.0
#' pc <- biodiv_connectivity(habitat = r_hab, resistance = r_res, disp_dist_m = 5000)
#' pc$PC
#' circ <- biodiv_connectivity(resistance = r_res, sources = c(1L, 36L), method = "circuit")
#' circ$circuit$effective_resistance
#' @export
biodiv_connectivity <- function(habitat = NULL,
                                resistance = NULL,
                                disp_dist_m = 2000,
                                sources = NULL,
                                targets = NULL,
                                directions = 8L,
                                total_landscape_area = NULL,
                                n_threads = 1L,
                                method = c("patch_lcp", "circuit", "omniscape"),
                                radius_cells = NULL,
                                block_size = 1L,
                                source_strength = NULL,
                                source_threshold = 0,
                                tol = 1e-8,
                                max_iter = 10000L,
                                compute_null = FALSE,
                                max_solves = 50000L,
                                circuit_solver = c("superposition_ic0", "pairwise_jacobi")) {
  method <- match.arg(method)
  circuit_solver <- match.arg(circuit_solver)
  if (is.null(habitat) && is.null(resistance)) {
    stop("Supply at least one of `habitat` (binary SpatRaster) or `resistance` (SpatRaster).", call. = FALSE)
  }
  if (!is.numeric(directions) || length(directions) != 1L || !is.finite(directions) ||
      directions != floor(directions) || !(as.integer(directions) %in% c(4L, 8L))) {
    stop("`directions` must be a single integer equal to 4L or 8L.", call. = FALSE)
  }
  dir_use <- as.integer(directions)
  # Check the maximum directed edge count before extracting any raster values.
  grid <- if (is.null(resistance)) habitat else resistance
  if (inherits(grid, "SpatRaster")) {
    circuit_edge_capacity_cpp(terra::nrow(grid), terra::ncol(grid), dir_use)
    .fc_check_planar_span(grid, "connectivity grid")
  }
  if (!is.numeric(disp_dist_m) || length(disp_dist_m) != 1L || !is.finite(disp_dist_m) || disp_dist_m <= 0) {
    stop("`disp_dist_m` must be a single strictly positive finite number.", call. = FALSE)
  }
  if (!is.null(total_landscape_area)) {
    if (!is.numeric(total_landscape_area) || length(total_landscape_area) != 1L ||
        !is.finite(total_landscape_area) || total_landscape_area <= 0) {
      stop("`total_landscape_area` must be NULL or a single strictly positive finite number.", call. = FALSE)
    }
  }
  nt <- .fc_resolve_threads(n_threads)

  res_out <- list(
    IIC = NA_real_, PC = NA_real_, n_patches = 0L,
    patches = NULL, dist_mat = NULL,
    patch_raster = NULL, dpc_raster = NULL,
    corridor = NULL,
    circuit = NULL,
    current = NULL,
    resistance = if (!is.null(resistance) && inherits(resistance, "SpatRaster")) resistance[[1L]] else NULL,
    metadata = list(
      method         = method,
      disp_dist_m    = as.numeric(disp_dist_m),
      directions     = dir_use,
      use_resistance = !is.null(resistance)
    )
  )

  if (!is.null(habitat)) {
    if (!inherits(habitat, "SpatRaster")) stop("`habitat` must be a `terra::SpatRaster`.", call. = FALSE)
    h1 <- habitat[[1L]]
    gs <- .fc_grid_metrics(h1, compute_area = TRUE, context = "`habitat`")
    hv <- terra::values(h1, mat = FALSE)
    bin_v <- ifelse(!is.na(hv) & hv > 0, 1L, 0L)

    # Cell area grid in km^2 (NA where habitat is NA so A_L defaults cleanly to valid domain)
    area_v <- gs$area_km2
    area_v[is.na(hv)] <- NA_real_

    use_res <- !is.null(resistance)
    res_v <- numeric(0)
    if (use_res) {
      if (!inherits(resistance, "SpatRaster") || !terra::compareGeom(h1, resistance[[1L]], lyrs = FALSE, stopOnError = FALSE)) {
        stop("`resistance` must be a `SpatRaster` aligned to `habitat`.", call. = FALSE)
      }
      res_v <- as.numeric(terra::values(resistance[[1L]], mat = FALSE))
    }

    al_val <- if (is.null(total_landscape_area)) 0.0 else as.numeric(total_landscape_area)
    pc <- patch_connectivity_cpp(
      bin_grid             = as.integer(bin_v),
      area_grid            = as.numeric(area_v),
      H                    = gs$H,
      W                    = gs$W,
      dx_row_m             = gs$dx_row_m,
      dy_m                 = gs$dy_m,
      res_grid             = res_v,
      use_resistance       = use_res,
      disp_dist_m          = as.numeric(disp_dist_m),
      total_landscape_area = al_val,
      directions           = dir_use,
      n_threads            = nt
    )

    r_pid <- terra::rast(h1); terra::values(r_pid) <- pc$patch_id_grid; names(r_pid) <- "patch_id"
    r_dpc <- terra::rast(h1)
    dpc_grid <- rep(NA_real_, terra::ncell(h1))
    if (pc$n_patches > 0L) {
      ok_p <- !is.na(pc$patch_id_grid)
      dpc_grid[ok_p] <- pc$patches$dPC[pc$patch_id_grid[ok_p]]
    }
    terra::values(r_dpc) <- dpc_grid
    names(r_dpc) <- "dPC"

    res_out$IIC          <- pc$IIC
    res_out$PC           <- pc$PC
    res_out$n_patches    <- pc$n_patches
    res_out$patches      <- pc$patches
    res_out$dist_mat     <- pc$dist_mat
    res_out$patch_raster <- r_pid
    res_out$dpc_raster   <- r_dpc
  }

  if (method == "patch_lcp" && !is.null(sources)) {
    r_ref <- if (!is.null(resistance)) resistance[[1L]] else habitat[[1L]]
    if (!inherits(r_ref, "SpatRaster")) stop("A `SpatRaster` `resistance` (or `habitat`) is required for corridors.", call. = FALSE)
    gs <- .fc_grid_steps_m(r_ref, context = if (!is.null(resistance)) "`resistance`" else "`habitat`")
    rv <- if (!is.null(resistance)) {
      as.numeric(terra::values(resistance[[1L]], mat = FALSE))
    } else {
      hv <- terra::values(habitat[[1L]], mat = FALSE)
      ifelse(is.na(hv), NA_real_, ifelse(hv > 0, 1.0, 10.0))
    }
    sc <- .fc_resolve_cells(sources, r_ref, arg_name = "sources")
    tc <- .fc_resolve_cells(targets, r_ref, arg_name = "targets")
    if (length(sc) == 0L) stop("`sources` resolved to zero valid raster cells.", call. = FALSE)

    dc <- dijkstra_corridor_cpp(
      res_grid         = rv,
      H                = gs$H,
      W                = gs$W,
      dx_row_m         = gs$dx_row_m,
      dy_m             = gs$dy_m,
      src_cells_1based = as.integer(sc),
      dst_cells_1based = as.integer(tc)
    )
    r_csrc <- terra::rast(r_ref); terra::values(r_csrc) <- dc$cost_src; names(r_csrc) <- "cost_src"
    if (length(tc) > 0L) {
      r_cdst <- terra::rast(r_ref); terra::values(r_cdst) <- dc$cost_dst; names(r_cdst) <- "cost_dst"
      r_corr <- terra::rast(r_ref); terra::values(r_corr) <- dc$corridor; names(r_corr) <- "corridor"
      lcp_xy <- if (length(dc$lcp_cells) > 0L) terra::xyFromCell(r_ref, dc$lcp_cells) else matrix(numeric(0), 0L, 2L)
      res_out$corridor <- list(
        raster    = c(r_csrc, r_cdst, r_corr),
        lcp_cost  = dc$lcp_cost,
        lcp_cells = dc$lcp_cells,
        lcp_xy    = lcp_xy
      )
    } else {
      res_out$corridor <- list(raster = r_csrc)
    }
  } else if (method == "circuit") {
    r_ref <- if (!is.null(resistance)) resistance[[1L]] else habitat[[1L]]
    if (!inherits(r_ref, "SpatRaster")) {
      stop("A `SpatRaster` `resistance` (or `habitat`) is required for `method = 'circuit'`.", call. = FALSE)
    }
    if (is.null(sources)) {
      stop("`sources` must be supplied when `method = 'circuit'`.", call. = FALSE)
    }
    if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0) {
      stop("`tol` must be a single strictly positive finite number.", call. = FALSE)
    }
    max_iter_i <- as.integer(max_iter)
    if (length(max_iter_i) != 1L || is.na(max_iter_i) || max_iter_i < 1L) {
      stop("`max_iter` must be a single integer >= 1.", call. = FALSE)
    }
    max_solves_i <- as.integer(max_solves)
    if (length(max_solves_i) != 1L || is.na(max_solves_i) || max_solves_i < 1L) {
      stop("`max_solves` must be a single integer >= 1.", call. = FALSE)
    }

    gs <- .fc_grid_steps_m(r_ref, context = if (!is.null(resistance)) "`resistance`" else "`habitat`")
    rv <- if (!is.null(resistance)) {
      as.numeric(terra::values(resistance[[1L]], mat = FALSE))
    } else {
      hv <- terra::values(habitat[[1L]], mat = FALSE)
      ifelse(is.na(hv), NA_real_, ifelse(hv > 0, 1.0, 10.0))
    }
    sc <- .fc_resolve_cells(sources, r_ref, arg_name = "sources")
    tc <- .fc_resolve_cells(targets, r_ref, arg_name = "targets")
    if (length(sc) == 0L) stop("`sources` resolved to zero valid raster cells.", call. = FALSE)
    pairwise_mode <- is.null(targets)

    cc <- circuit_solve_cpp(
      res_grid         = rv,
      H                = gs$H,
      W                = gs$W,
      dx_row_m         = gs$dx_row_m,
      dy_m             = gs$dy_m,
      directions       = dir_use,
      src_cells_1based = as.integer(sc),
      dst_cells_1based = as.integer(tc),
      pairwise_mode    = pairwise_mode,
      tol              = as.numeric(tol),
      max_iter         = max_iter_i,
      max_solves       = max_solves_i,
      n_threads        = nt,
      superposition    = identical(circuit_solver, "superposition_ic0")
    )

    r_curr <- terra::rast(r_ref)
    terra::values(r_curr) <- cc$current
    names(r_curr) <- "current"

    rmat <- cc$effective_resistance
    rownames(rmat) <- paste0("cell_", sc)
    colnames(rmat) <- if (pairwise_mode) paste0("cell_", sc) else paste0("cell_", tc)

    diag_df <- cc$diagnostics
    res_out$current <- r_curr
    res_out$resistance <- r_ref
    res_out$circuit <- list(
      mode                   = if (pairwise_mode) "pairwise" else "source_to_target",
      effective_resistance   = rmat,
      source_cells           = as.integer(sc),
      target_cells           = if (pairwise_mode) as.integer(sc) else as.integer(tc),
      n_components           = as.integer(cc$n_components),
      n_solves               = nrow(diag_df),
      all_converged          = all(diag_df$converged),
      max_kirchhoff_residual = if (nrow(diag_df) > 0L) max(diag_df$kirchhoff_residual, na.rm = TRUE) else 0.0,
      tol                    = as.numeric(tol),
      max_iter               = max_iter_i,
      diagnostics            = diag_df,
      units_note             = paste0(
        "Conductance g_ij = 2 / (d_ij * (R_i + R_j)) with d_ij in metres; ",
        "R_eff is in resistance * metre units (not Circuitscape unit-cell steps)."
      )
    )
    res_out$metadata$tol                    <- as.numeric(tol)
    res_out$metadata$max_iter               <- max_iter_i
    res_out$metadata$all_converged          <- res_out$circuit$all_converged
    res_out$metadata$max_kirchhoff_residual <- res_out$circuit$max_kirchhoff_residual
    if (identical(circuit_solver, "superposition_ic0")) {
      res_out$circuit$n_linear_solves <- cc$n_linear_solves
      res_out$circuit$residual_upper_bound <- cc$residual_upper_bound
      res_out$circuit$n_fallback_components <- cc$n_high_contrast_fallback + cc$n_other_fallback
      if (cc$n_high_contrast_fallback > 0L) {
        warning(sprintf(
          "Circuit superposition fell back to pairwise Jacobi-PCG in %d component(s) with resistance contrast >= 1e9.",
          cc$n_high_contrast_fallback
        ), call. = FALSE)
      }
      if (cc$n_other_fallback > 0L) {
        warning(sprintf(
          "Circuit superposition fell back to pairwise Jacobi-PCG in %d component(s) due to its memory or residual guard.",
          cc$n_other_fallback
        ), call. = FALSE)
      }
    }
    if (nrow(diag_df) > 0L && any(!diag_df$converged)) {
      n_fail <- sum(!diag_df$converged, na.rm = TRUE)
      warning(sprintf(
        paste0(
          "biodiv_connectivity(method = 'circuit'): %d of %d Jacobi-PCG solve(s) did not converge ",
          "within max_iter = %d (max relative Kirchhoff residual = %.3e, tol = %.3e). ",
          "Extreme resistance/barrier contrasts (>= 1e9) can prevent Jacobi-PCG convergence; ",
          "use NA for impassable barriers or keep finite barrier contrasts below 1e9."
        ),
        n_fail, nrow(diag_df), max_iter_i, res_out$circuit$max_kirchhoff_residual, as.numeric(tol)
      ), call. = FALSE)
    }
  } else if (method == "omniscape") {
    if (is.null(resistance) || !inherits(resistance, "SpatRaster")) {
      stop("`resistance` (single-layer SpatRaster) is required for `method = 'omniscape'`.", call. = FALSE)
    }
    if (is.null(radius_cells) || !is.numeric(radius_cells) || length(radius_cells) != 1L ||
        !is.finite(radius_cells) || radius_cells != floor(radius_cells) ||
        radius_cells < 1 || radius_cells > .Machine$integer.max) {
      stop("`radius_cells` must be a single positive integer in R's integer range.", call. = FALSE)
    }
    if (!is.numeric(block_size) || length(block_size) != 1L || !is.finite(block_size) ||
        block_size != floor(block_size) || block_size < 1 ||
        block_size > .Machine$integer.max || (as.integer(block_size) %% 2L) == 0L) {
      stop("`block_size` must be a single positive odd integer (Omniscape.jl requirement).", call. = FALSE)
    }
    if (!is.numeric(source_threshold) || length(source_threshold) != 1L || !is.finite(source_threshold)) {
      stop("`source_threshold` must be a single finite numeric value.", call. = FALSE)
    }
    if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0) {
      stop("`tol` must be a single strictly positive finite number.", call. = FALSE)
    }
    max_iter_i <- as.integer(max_iter)
    max_solves_i <- as.integer(max_solves)
    if (length(max_iter_i) != 1L || is.na(max_iter_i) || max_iter_i < 1L) {
      stop("`max_iter` must be a single integer >= 1.", call. = FALSE)
    }
    if (length(max_solves_i) != 1L || is.na(max_solves_i) || max_solves_i < 1L) {
      stop("`max_solves` must be a single integer >= 1.", call. = FALSE)
    }

    r_ref <- resistance[[1L]]
    gs <- .fc_grid_steps_m(r_ref, context = "`resistance`")
    rv <- as.numeric(terra::values(r_ref, mat = FALSE))
    if (is.null(source_strength)) {
      # Only conductive cells have a defined reciprocal resistance.
      conductive <- is.finite(rv) & rv > 0
      sv <- rep(NA_real_, length(rv))
      sv[conductive] <- 1 / rv[conductive]
    } else {
      if (!inherits(source_strength, "SpatRaster") || terra::nlyr(source_strength) != 1L) {
        stop("`source_strength` must be NULL or a single-layer `terra::SpatRaster`.", call. = FALSE)
      }
      tryCatch(
        terra::compareGeom(r_ref, source_strength, stopOnError = TRUE),
        error = function(e) {
          stop("`source_strength` geometry does not match `resistance`: ", conditionMessage(e), call. = FALSE)
        }
      )
      sv <- as.numeric(terra::values(source_strength, mat = FALSE))
    }

    om <- omniscape_cpp(
      res_grid         = rv,
      src_grid         = sv,
      H                = gs$H,
      W                = gs$W,
      dx_row_m         = gs$dx_row_m,
      dy_m             = gs$dy_m,
      directions       = dir_use,
      radius_cells     = as.integer(radius_cells),
      block_size       = as.integer(block_size),
      source_threshold = as.numeric(source_threshold),
      tol              = as.numeric(tol),
      max_iter         = max_iter_i,
      compute_null     = isTRUE(compute_null),
      max_solves       = max_solves_i,
      n_threads        = nt
    )

    r_curr <- terra::rast(r_ref)
    terra::values(r_curr) <- om$current
    names(r_curr) <- "current"
    if (isTRUE(compute_null)) {
      r_fp <- terra::rast(r_ref); terra::values(r_fp) <- om$flow_potential; names(r_fp) <- "flow_potential"
      r_nc <- terra::rast(r_ref); terra::values(r_nc) <- om$norm_current;   names(r_nc) <- "norm_current"
      r_curr <- c(r_curr, r_fp, r_nc)
    }

    res_out$current <- r_curr
    res_out$resistance <- r_ref
    res_out$circuit <- list(
      mode                   = "omniscape",
      polarity               = "target_grounded_sources_injected",
      radius_cells           = as.integer(radius_cells),
      block_size             = as.integer(block_size),
      source_threshold       = as.numeric(source_threshold),
      compute_null           = isTRUE(compute_null),
      n_targets              = as.integer(om$n_targets),
      n_solves               = as.integer(om$n_solves),
      all_converged          = isTRUE(om$all_converged),
      max_kirchhoff_residual = as.numeric(om$max_kirchhoff_residual),
      max_iterations         = as.integer(om$max_iterations),
      tol                    = as.numeric(tol),
      units_note             = paste0(
        "Omniscape.jl-polarity moving-window current: grounded target block receives ",
        "total current equal to target strength injected proportionally across circular-",
        "window sources (> source_threshold). Conductance g_ij = 2 / (d_ij * (R_i + R_j))."
      )
    )
    res_out$metadata$radius_cells           <- as.integer(radius_cells)
    res_out$metadata$block_size             <- as.integer(block_size)
    res_out$metadata$compute_null           <- isTRUE(compute_null)
    res_out$metadata$tol                    <- as.numeric(tol)
    res_out$metadata$all_converged          <- isTRUE(om$all_converged)
    res_out$metadata$max_kirchhoff_residual <- as.numeric(om$max_kirchhoff_residual)
    if (!isTRUE(om$all_converged)) {
      n_fail_om <- if (!is.null(om$n_nonconverged)) as.integer(om$n_nonconverged) else NA_integer_
      warning(sprintf(
        paste0(
          "biodiv_connectivity(method = 'omniscape'): %s of %d Jacobi-PCG window solve(s) did not converge ",
          "within max_iter = %d (max relative Kirchhoff residual = %.3e, tol = %.3e). ",
          "Extreme resistance/barrier contrasts (>= 1e9) can prevent Jacobi-PCG convergence; ",
          "use NA for impassable barriers or keep finite barrier contrasts below 1e9."
        ),
        if (is.na(n_fail_om)) "one or more" else as.character(n_fail_om),
        as.integer(om$n_solves), max_iter_i, as.numeric(om$max_kirchhoff_residual), as.numeric(tol)
      ), call. = FALSE)
    }
  }

  out_obj <- structure(res_out, class = "biodiv_connectivity")
  .fc_attach_meta(
    out_obj,
    function_name = "biodiv_connectivity",
    n_threads     = nt,
    parity_ref    = switch(method,
      patch_lcp = "Saura2007;Dijkstra1959",
      circuit   = "McRae2008",
      omniscape = "Landau2021"
    ),
    extra         = list(
      method = method,
      directions = dir_use,
      has_patches = is.finite(res_out$n_patches) && res_out$n_patches > 0L,
      has_corridor = !is.null(res_out$corridor)
    )
  )
}

#' @export
print.biodiv_connectivity <- function(x, ...) {
  m <- if (!is.null(x$metadata$method)) x$metadata$method else "patch_lcp"
  cat(sprintf("<biodiv_connectivity> method='%s' | %d habitat patch(es) | IIC=%.5f | PC=%.5f (disp=%.0f m)\n",
              m, x$n_patches, x$IIC, x$PC, x$metadata$disp_dist_m))
  if (!is.null(x$corridor) && !is.null(x$corridor$lcp_cost)) {
    cat(sprintf("  Least-cost corridor: LCP cost = %.2f (%d cells)\n",
                x$corridor$lcp_cost, length(x$corridor$lcp_cells)))
  }
  if (!is.null(x$circuit)) {
    if (identical(x$circuit$mode, "omniscape")) {
      cat(sprintf("  Omniscape: %d target(s) (%d solve(s)) | radius=%d, block=%d | converged=%s | max_kirchhoff=%.2e\n",
                  x$circuit$n_targets, x$circuit$n_solves, x$circuit$radius_cells,
                  x$circuit$block_size, x$circuit$all_converged, x$circuit$max_kirchhoff_residual))
    } else {
      cat(sprintf("  Circuit (%s): %d solve(s) across %d component(s) | converged=%s | max_kirchhoff=%.2e\n",
                  x$circuit$mode, x$circuit$n_solves, x$circuit$n_components,
                  x$circuit$all_converged, x$circuit$max_kirchhoff_residual))
    }
  }
  invisible(x)
}

#' @export
summary.biodiv_connectivity <- function(object, ...) {
  m <- if (!is.null(object$metadata$method)) as.character(object$metadata$method)[1L] else "patch_lcp"
  lcp_cost <- if (!is.null(object$corridor) && !is.null(object$corridor$lcp_cost)) {
    as.numeric(object$corridor$lcp_cost)[1L]
  } else {
    NA_real_
  }
  n_solves <- if (!is.null(object$circuit) && !is.null(object$circuit$n_solves)) {
    as.integer(object$circuit$n_solves)[1L]
  } else {
    NA_integer_
  }
  all_conv <- if (!is.null(object$circuit) && !is.null(object$circuit$all_converged)) {
    isTRUE(object$circuit$all_converged)
  } else {
    NA
  }
  max_kr <- if (!is.null(object$circuit) && !is.null(object$circuit$max_kirchhoff_residual)) {
    as.numeric(object$circuit$max_kirchhoff_residual)[1L]
  } else {
    NA_real_
  }
  data.frame(
    method                 = m,
    n_patches              = as.integer(object$n_patches)[1L],
    IIC                    = as.numeric(object$IIC)[1L],
    PC                     = as.numeric(object$PC)[1L],
    lcp_cost               = lcp_cost,
    n_solves               = n_solves,
    all_converged          = all_conv,
    max_kirchhoff_residual = max_kr,
    stringsAsFactors       = FALSE
  )
}
