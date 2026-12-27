# Staged drop-in upgrade for `fastcons::biodiv_climate_velocity()` (v1.1.0)
# Preserves 100% bitwise parity for v1.0.0 defaults (`method = "gradient"` and
# `method = "analogue", direction = "forward", metric = "box", return_availability = FALSE`).

# Internal helper: overflow-guarded Mahony et al. (2017) 1-df half-normal sigma dissimilarity
# Maps Mahalanobis distance D_M >= 0 (df = P) -> sigma in [0, Inf):
#   sigma(0, P) == 0, sigma(|z|, 1) == |z|.
# For finite D_M <= 1e150, evaluates exact log-tail pchisq(D_M^2, df) -> -qnorm(log_s - log(2)).
# For huge finite D_M > 1e150 where D_M^2 would overflow binary64, returns D_M directly
# (asymptotically exact to 0 ULP in binary64 because log(D_M)/D_M^2 < 1e-297 << eps_mach,
# and exact analytically for df = 1).
.fc_mahal_to_sigma <- function(d_m, df) {
  out <- rep(NA_real_, length(d_m))
  fin <- is.finite(d_m)
  if (!any(fin)) return(out)
  dm <- pmax(0.0, as.numeric(d_m[fin]))
  res <- numeric(length(dm))
  idx_pos <- which(dm > 0.0)
  if (length(idx_pos) > 0L) {
    d_pos <- dm[idx_pos]
    big <- d_pos > 1e150
    if (any(!big)) {
      log_s <- stats::pchisq(d_pos[!big]^2, df = df, lower.tail = FALSE, log.p = TRUE)
      # half-normal tail: P(|Z| > sigma) = S => P(Z < -sigma) = 0.5 * S => sigma = -qnorm(log(0.5 * S), log.p = TRUE)
      res[idx_pos[!big]] <- pmax(0.0, -stats::qnorm(log_s - log(2.0), lower.tail = TRUE, log.p = TRUE))
    }
    if (any(big)) {
      res[idx_pos[big]] <- d_pos[big]
    }
  }
  out[fin] <- res
  out
}

# Vectorized inverse of .fc_mahal_to_sigma(): converts sigma threshold tau_sigma -> L2 Mahalanobis radius tau_M
# Use the limiting identity before the inverse chi-squared tail loses range.
.fc_sigma_to_mahal <- function(tau_sigma, df) {
  ts <- as.numeric(tau_sigma)
  if (length(ts) == 0L || any(!is.finite(ts) | ts < 0)) {
    stop("Sigma tolerance must be non-negative finite.", call. = FALSE)
  }
  out <- numeric(length(ts))
  idx_pos <- which(ts > 0.0)
  if (length(idx_pos) > 0L) {
    t_pos <- ts[idx_pos]
    # qchisq can return Inf even below the squaring limit. At this scale
    # the relative tail correction is below binary64 precision for integer df.
    big <- t_pos > 1e20
    if (any(!big)) {
      log_s <- stats::pnorm(t_pos[!big], lower.tail = FALSE, log.p = TRUE) + log(2.0)
      out[idx_pos[!big]] <- sqrt(stats::qchisq(log_s, df = df, lower.tail = FALSE, log.p = TRUE))
    }
    if (any(big)) {
      out[idx_pos[big]] <- t_pos[big]
    }
  }
  out
}

# Internal helper: compute whitening matrix W (rows = whitened dims, Z = X %*% t(W))
.fc_validate_whitening <- function(ridge, pca_keep_var, shrinkage) {
  if (!is.numeric(ridge) || length(ridge) != 1L || !is.finite(ridge) || ridge < 0.0) {
    stop("`ridge` must be a non-negative finite scalar.", call. = FALSE)
  }
  if (!is.numeric(pca_keep_var) || length(pca_keep_var) != 1L ||
      !is.finite(pca_keep_var) || pca_keep_var <= 0.0 || pca_keep_var > 1.0) {
    stop("`pca_keep_var` must be in (0, 1].", call. = FALSE)
  }
  if (!is.null(shrinkage) && (!is.numeric(shrinkage) || length(shrinkage) != 1L ||
      !is.finite(shrinkage) || shrinkage < 0.0 || shrinkage > 1.0)) {
    stop("`shrinkage` must be NULL or a scalar in [0, 1].", call. = FALSE)
  }
}

.fc_cov_whitening <- function(covariance, cov_mode, ridge, pca_keep_var, shrinkage) {
  dimension <- ncol(covariance)
  trace_mean <- mean(diag(covariance))
  if (!is.finite(trace_mean) || trace_mean <= 0.0) {
    stop("Baseline climate covariance has no positive variance.", call. = FALSE)
  }
  cond <- kappa(covariance, exact = TRUE)
  if (!is.finite(cond) || cond > 1e3) {
    warning(sprintf("Baseline covariance kappa = %.3g exceeds 1e3. Consider shrinkage or PCA whitening.",
                    cond), call. = FALSE)
  }
  eigenvalues <- NULL
  if (cov_mode == "pca" || (cov_mode == "shrinkage" && is.null(shrinkage))) {
    decomposition <- eigen(covariance, symmetric = TRUE)
    eigenvalues <- decomposition$values
  }
  if (cov_mode == "pca") {
    positive <- which(eigenvalues > eigenvalues[1L] * .Machine$double.eps * dimension)
    explained <- cumsum(eigenvalues[positive]) / sum(eigenvalues[positive])
    explained[length(explained)] <- 1.0
    kept <- seq_len(which(explained >= pca_keep_var)[1L])
    transform <- sweep(decomposition$vectors[, kept, drop = FALSE], 2L,
                       sqrt(eigenvalues[kept]), "/")
    return(list(transform = transform, cond = cond, components = kept,
                loadings = decomposition$vectors[, kept, drop = FALSE], shrinkage = 0.0))
  }
  if (cov_mode == "shrinkage") {
    if (is.null(shrinkage)) {
      excess <- max(0.0, max(eigenvalues) - 1000.0 * min(eigenvalues))
      shrinkage <- excess / (excess + 999.0 * trace_mean)
    }
    covariance <- (1.0 - shrinkage) * covariance + diag(shrinkage * trace_mean, dimension)
  }
  local_ridge <- diag(ridge * max(1.0, trace_mean), dimension)
  factor <- tryCatch(chol(covariance + local_ridge), error = function(error) {
    stop("Climate covariance is singular. Use positive ridge, shrinkage or PCA whitening.",
         call. = FALSE)
  })
  list(transform = backsolve(factor, diag(dimension)), cond = cond,
       components = seq_len(dimension), loadings = NULL,
       shrinkage = if (is.null(shrinkage)) 0.0 else shrinkage)
}

.fc_complete_climate_rows <- function(climate) {
  rowSums(!is.finite(climate)) == 0L
}

.fc_box_tolerance <- function(tol, baseline_sd) {
  D <- length(baseline_sd)
  if (is.null(tol)) {
    return(ifelse(is.finite(baseline_sd) & baseline_sd > 0, 0.25 * baseline_sd, 0.1))
  }
  if (!(length(tol) %in% c(1L, D))) {
    stop(sprintf("`tol` must have length 1 or %d (matching `nlyr(cur)`).", D), call. = FALSE)
  }
  tolerance <- rep_len(as.numeric(tol), D)
  if (any(!is.finite(tolerance) | tolerance <= 0)) {
    stop("All `tol` entries must be positive finite numbers.", call. = FALSE)
  }
  tolerance
}

.fc_prepare_climate_metric <- function(cm, fm, metric, tol, scale, cov_mat, ridge,
                                       cov_mode, pca_keep_var, shrinkage) {
  D <- ncol(cm)
  ok_c <- .fc_complete_climate_rows(cm)
  if (metric != "box" && !any(ok_c)) stop("No complete baseline climate cells found.", call. = FALSE)
  cm_ok <- cm[ok_c, , drop = FALSE]

  cov_source <- "none"
  baseline_sd <- apply(cm_ok, 2L, stats::sd)
  sd_vec <- baseline_sd
  sd_vec[!is.finite(sd_vec) | sd_vec <= 0] <- 1.0

  if (metric == "box") {
    tol_v <- .fc_box_tolerance(tol, baseline_sd)
    return(list(
      cm_t = cm, fm_t = fm, tol_v = tol_v, metric_code = 0L,
      cov_source = cov_source, tol_reported = tol_v, W = NULL, sd_vec = sd_vec,
      baseline_support = ok_c
    ))
  }

  if (metric == "euclidean") {
    if (isTRUE(scale)) {
      cm_t <- sweep(cm, 2L, sd_vec, "/")
      fm_t <- sweep(fm, 2L, sd_vec, "/")
      W <- diag(1.0 / sd_vec, nrow = D, ncol = D)
    } else {
      cm_t <- cm
      fm_t <- fm
      W <- diag(1.0, nrow = D, ncol = D)
    }
    tau <- if (is.null(tol)) 0.25 * sqrt(D) else {
      if (length(tol) != 1L || !is.finite(tol) || tol <= 0) {
        stop("For `metric = 'euclidean'`, `tol` must be a single positive finite scalar.", call. = FALSE)
      }
      as.numeric(tol)
    }
    return(list(
      cm_t = cm_t, fm_t = fm_t, tol_v = rep(tau, D), metric_code = 1L,
      cov_source = if (isTRUE(scale)) "spatial_sd" else "unscaled",
      tol_reported = tau, W = W, sd_vec = sd_vec
    ))
  }

  # Mahalanobis or Sigma: build regularized SPD covariance -> Cholesky whitening W = backsolve(chol(S_reg), I)
  if (!is.null(cov_mat)) {
    S <- as.matrix(cov_mat)
    storage.mode(S) <- "double"
    if (nrow(S) != D || ncol(S) != D || any(!is.finite(S))) {
      stop(sprintf("`cov_mat` must be a finite %d x %d symmetric positive-definite matrix.", D, D), call. = FALSE)
    }
    if (max(abs(S - t(S))) > 1e-8 * max(1.0, max(abs(S)))) {
      stop("`cov_mat` must be symmetric.", call. = FALSE)
    }
    S <- 0.5 * (S + t(S))
    cov_source <- "user"
  } else {
    S <- stats::cov(cm_ok)
    if (!is.matrix(S)) S <- matrix(S, 1L, 1L)
    S <- 0.5 * (S + t(S))
    cov_source <- "spatial"
    if (metric == "sigma") {
      warning(
        "`metric = 'sigma'` called with `cov_mat = NULL`: using regularized baseline spatial covariance ",
        "(not historical interannual covariance ICV). Interpret values as spatially scaled Mahalanobis sigma.",
        call. = FALSE
      )
    }
  }

  whitening <- .fc_cov_whitening(S, cov_mode, ridge, pca_keep_var, shrinkage)
  cm_t <- cm %*% whitening$transform
  fm_t <- fm %*% whitening$transform
  rank <- ncol(whitening$transform)

  if (metric == "mahalanobis") {
    tau <- if (is.null(tol)) 0.25 * sqrt(rank) else {
      if (length(tol) != 1L || !is.finite(tol) || tol <= 0) {
        stop("For `metric = 'mahalanobis'`, `tol` must be a single positive finite scalar.", call. = FALSE)
      }
      as.numeric(tol)
    }
    tau_rep <- tau
  } else {
    # metric == "sigma"
    tau_sig <- if (is.null(tol)) 1.0 else {
      if (length(tol) != 1L || !is.finite(tol) || tol <= 0) {
        stop("For `metric = 'sigma'`, `tol` must be a single positive finite scalar (sigma units).", call. = FALSE)
      }
      as.numeric(tol)
    }
    tau <- .fc_sigma_to_mahal(tau_sig, df = rank)
    tau_rep <- tau_sig
  }

  list(
    cm_t = cm_t, fm_t = fm_t, tol_v = rep(tau, rank), metric_code = 1L,
    cov_source = cov_source, tol_reported = tau_rep, W = whitening$transform,
    sd_vec = sd_vec, whitening = whitening
  )
}

#' C++17 OpenMP Gradient (`gVoCC`), Multivariate Analogue (`dVoCC`) & Minimum Cumulative Exposure (`MCE`) Climate Velocity
#'
#' Computes gradient-based climate velocity (`gVoCC`), exact multivariate
#' distance-based climate-analogue velocity (`dVoCC`: forward, backward, or
#' both; box, Euclidean, Mahalanobis, or Mahony et al. 2017 \eqn{\sigma}-dissimilarity;
#' optional dispersal-radius analogue availability and barrier-respecting path
#' distance), and Dobrowski & Parks (2016) Minimum Cumulative Exposure (`MCE`,
#' with optional McGuire et al., 2016 warming-penalty resistance) in compiled
#' C++17 + OpenMP.
#'
#' @param cur Baseline `terra::SpatRaster`.
#' @param fut Future `terra::SpatRaster` aligned to `cur`.
#'   Unique variable names are matched to the baseline order before calculation.
#'   Both stacks may instead be unnamed (all blank or repeated default `lyr.1`
#'   labels), in which case layers are paired by position. Other duplicate,
#'   partial or mismatched names are rejected.
#' @param method `"gradient"` (`gVoCC`), `"analogue"` (`dVoCC`), or `"mce"`
#'   (Minimum Cumulative Exposure).
#' @param direction Direction of climate tracking: `"forward"` (default;
#'   baseline -> future), `"backward"` (future -> baseline source), or `"both"`.
#' @param metric Climate-space distance metric for `"analogue"` and `"mce"`:
#'   `"box"` (default; `VoCC::dVoCC` hypercube), `"euclidean"`,
#'   `"mahalanobis"`, or `"sigma"` (Mahony et al. 2017).
#' @param dt_yr Elapsed time interval in years (default `50`).
#' @param tol Climate-matching tolerance (vector or scalar for `"box"`, scalar
#'   for `"euclidean"`/`"mahalanobis"`/`"sigma"`). `NULL` uses automatic defaults.
#'   For `"box"`, each default is 0.25 times the baseline SD over cells with
#'   finite values in every predictor, or 0.1 if the SD is zero or undefined.
#'   Both tracking directions and the availability calculation use these tolerances.
#' @param scale Logical; standardize predictors by baseline SD for
#'   `metric = "euclidean"` (default `TRUE`).
#' @param cov_mat Optional symmetric positive-definite `P x P` covariance matrix
#'   (e.g., interannual variability \eqn{\Sigma_{\mathrm{ICV}}}) for
#'   `metric = "mahalanobis"` or `"sigma"`.
#' @param ridge Diagonal ridge regularization factor for covariance inversion
#'   (default `1e-8`).
#' @param min_grad_per_km Spatial gradient floor for `method = "gradient"`
#'   (default `1e-4`).
#' @param max_dist_km Maximum geographic search radius in km (default `Inf`).
#' @param return_availability Logical; if `TRUE` (requires finite `max_dist_km`),
#'   also returns `analog_count` and `min_clim_dist` within `max_dist_km`.
#' @param barriers Optional aligned `SpatRaster` where cells `> 0` mark
#'   impassable hard barriers (e.g., sea). Triggers barrier-respecting Dijkstra
#'   path velocity in `"analogue"` and masks traversal in `"mce"`.
#' @param resistance Optional aligned positive `SpatRaster` of movement
#'   resistance (`NA` or `<= 0` = impassable barrier).
#' @param traversal_climate Climate surface traversed during `method = "mce"`:
#'   `"baseline"` (default, Dobrowski & Parks 2016), `"midpoint"`, or `"future"`.
#' @param n_bins Optional integer hint for binned MCE bin count per axis (if
#'   `NULL`, uses `tol` as bin width).
#' @param exact_per_cell Logical; if `TRUE`, runs bounded per-cell exact
#'   Dijkstra in barrier `"analogue"` and `"mce"` (verified against a pure-R
#'   reference Dijkstra solver on tested projected fixtures). Use exact mode
#'   for cell-level inference with finite `max_dist_km` or `max_cost`. Default
#'   `FALSE` solves bin-centroid multi-source Dijkstra (exact on the binned
#'   surrogate, approximate relative to per-cell targets). Binned mode rechecks
#'   zero-distance matches against the focal cell and uses the exact search
#'   when that comparison fails. `$approximate_matches` flags results obtained
#'   from bin-centroid searches.
#' @param max_cost Maximum cumulative exposure cutoff for `method = "mce"`
#'   (default `Inf`).
#' @param base_step_cost Small positive baseline step cost in `method = "mce"`
#'   breaking zero-exposure flat ties toward shorter paths (default `1e-6`).
#' @param warm_penalty Optional non-negative McGuire et al. (2016) penalty on
#'   intervening warming transitions (uses layer 1 as primary thermal variable;
#'   default `0`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#' @param cov_mode Use baseline or supplied covariance as given, with
#'   optional `"shrinkage"` or `"pca"` whitening.
#' @param pca_keep_var Minimum cumulative variance retained by PCA.
#' @param shrinkage Optional fraction in `[0, 1]` for diagonal target
#'   shrinkage. `NULL` uses the minimum fraction required for kappa 1000.
#' @param allow_quadratic Permit a large analogue candidate-pair count
#'   after spatial and climate indexing.
#'
#' @return Object of class `"biodiv_vocc"` with `$raster`, `$summary`,
#'   `$no_analogue_pct`, and `$metadata`.
#' @references
#' Loarie, S. R., Duffy, P. B., Hamilton, H., Asner, G. P., Field, C. B. &
#' Ackerly, D. D. (2009). The velocity of climate change. *Nature*, 462(7276),
#' 1052-1055. <https://doi.org/10.1038/nature08649>.
#'
#' Burrows, M. T., Schoeman, D. S., Buckley, L. B., Moore, P., Poloczanska,
#' E. S., Brander, K. M., Brown, C., Bruno, J. F., Duarte, C. M., Halpern,
#' B. S., Holding, J., Kappel, C. V., Kiessling, W., O'Connor, M. I., Pandolfi,
#' J. M., Parmesan, C., Schwing, F. B., Sydeman, W. J. & Richardson, A. J.
#' (2011). The pace of shifting climate in marine and terrestrial ecosystems.
#' *Science*, 334(6056), 652-655. <https://doi.org/10.1126/science.1210288>.
#'
#' Hamann, A., Roberts, D. R., Barber, Q. E., Carroll, C. & Nielsen, S. E.
#' (2015). Velocity of climate change algorithms for guiding conservation and
#' management. *Global Change Biology*, 21(2), 997-1004.
#' <https://doi.org/10.1111/gcb.12736>.
#'
#' Carroll, C., Lawler, J. J., Roberts, D. R. & Hamann, A. (2015). Biotic and
#' climatic velocity identify contrasting areas of vulnerability to climate
#' change. *PLOS ONE*, 10(10), e0140486.
#' <https://doi.org/10.1371/journal.pone.0140486>.
#'
#' Dobrowski, S. Z. & Parks, S. A. (2016). Climate change velocity
#' underestimates climate change exposure in mountainous regions. *Nature
#' Communications*, 7(1), 12349. <https://doi.org/10.1038/ncomms12349>.
#'
#' McGuire, J. L., Lawler, J. J., McRae, B. H., Nuñez, T. A. & Theobald, D. M.
#' (2016). Achieving climate connectivity in a fragmented landscape.
#' *Proceedings of the National Academy of Sciences*, 113(26), 7195-7200.
#' <https://doi.org/10.1073/pnas.1602817113>.
#'
#' Mahony, C. R., Cannon, A. J., Wang, T. & Aitken, S. N. (2017). A closer look
#' at novel climates: new methods and insights at continental to landscape
#' scales. *Global Change Biology*, 23(9), 3934-3955.
#' <https://doi.org/10.1111/gcb.13645>.
#'
#' García Molinos, J., Schoeman, D. S., Brown, C. J. & Burrows, M. T. (2019).
#' VoCC: An R package for calculating the velocity of climate change and
#' related climatic metrics. *Methods in Ecology and Evolution*, 10(12),
#' 2195-2202. <https://doi.org/10.1111/2041-210X.13295>.
#' @export
biodiv_climate_velocity <- function(cur,
                                    fut,
                                    method = c("gradient", "analogue", "mce"),
                                    dt_yr = 50,
                                    tol = NULL,
                                    min_grad_per_km = 1e-4,
                                    max_dist_km = Inf,
                                    n_threads = 1L,
                                    direction = c("forward", "backward", "both"),
                                    metric = c("box", "euclidean", "mahalanobis", "sigma"),
                                    scale = TRUE,
                                    cov_mat = NULL,
                                    ridge = 1e-8,
                                    return_availability = FALSE,
                                    barriers = NULL,
                                    resistance = NULL,
                                    traversal_climate = c("baseline", "midpoint", "future"),
                                    n_bins = NULL,
                                    exact_per_cell = FALSE,
                                    max_cost = Inf,
                                    base_step_cost = 1e-6,
                                    warm_penalty = 0,
                                    cov_mode = c("baseline", "shrinkage", "pca"),
                                    pca_keep_var = 0.95,
                                    shrinkage = NULL,
                                    allow_quadratic = FALSE) {
  method <- match.arg(method)
  direction <- match.arg(direction)
  metric <- match.arg(metric)
  cov_mode <- match.arg(cov_mode)
  traversal_climate <- match.arg(traversal_climate)

  if (!inherits(cur, "SpatRaster") || !inherits(fut, "SpatRaster")) {
    stop("`cur` and `fut` must be aligned `terra::SpatRaster` objects.", call. = FALSE)
  }
  if (!terra::compareGeom(cur, fut, lyrs = FALSE, stopOnError = FALSE)) {
    stop("`cur` and `fut` must share identical raster geometry.", call. = FALSE)
  }
  if (terra::nlyr(cur) != terra::nlyr(fut)) {
    stop("`cur` and `fut` must have the same number of layers.", call. = FALSE)
  }
  fut <- .fc_align_climate(cur, fut)
  dt_yr <- as.numeric(dt_yr)
  if (length(dt_yr) != 1L || !is.finite(dt_yr) || dt_yr <= 0) {
    stop("`dt_yr` must be a positive finite number.", call. = FALSE)
  }
  if (!is.numeric(max_dist_km) || length(max_dist_km) != 1L || is.na(max_dist_km) || max_dist_km <= 0) {
    stop("`max_dist_km` must be a single positive number (or Inf).", call. = FALSE)
  }
  if (isTRUE(return_availability) && !is.finite(max_dist_km)) {
    stop("`return_availability = TRUE` requires a finite positive `max_dist_km`.", call. = FALSE)
  }
  if (!is.numeric(base_step_cost) || length(base_step_cost) != 1L || !is.finite(base_step_cost) || base_step_cost < 0) {
    stop("`base_step_cost` must be a single non-negative finite number.", call. = FALSE)
  }
  if (!is.numeric(warm_penalty) || length(warm_penalty) != 1L || !is.finite(warm_penalty) || warm_penalty < 0) {
    stop("`warm_penalty` must be a single non-negative finite number.", call. = FALSE)
  }
  use_barrier_path <- method == "mce" || !is.null(barriers) || !is.null(resistance)
  if (method == "gradient" || use_barrier_path) {
    .fc_check_planar_span(cur, "cur")
  }
  if (method == "gradient" && (!is.numeric(min_grad_per_km) || length(min_grad_per_km) != 1L ||
      !is.finite(min_grad_per_km) || min_grad_per_km <= 0)) {
    stop("`min_grad_per_km` must be a positive finite number.", call. = FALSE)
  }
  if (method == "gradient" || (!use_barrier_path && direction == "forward" &&
                               metric == "box" && !isTRUE(return_availability))) {
    return(.fc_forward_velocity(cur, fut, method, dt_yr, tol, min_grad_per_km,
                                       max_dist_km, n_threads))
  }
  .fc_validate_whitening(ridge, pca_keep_var, shrinkage)
  nt <- .fc_resolve_threads(n_threads)
  gs <- .fc_grid_steps_m(cur[[1L]], context = "`cur`")

  # Extract matrices and apply climate metric transform
  D <- terra::nlyr(cur)
  cm <- terra::values(cur, mat = TRUE)
  fm <- terra::values(fut, mat = TRUE)
  storage.mode(cm) <- "double"
  storage.mode(fm) <- "double"
  nc_tot <- terra::ncell(cur[[1L]])

  prep <- .fc_prepare_climate_metric(cm, fm, metric, tol, scale, cov_mat, ridge,
                                     cov_mode, pca_keep_var, shrinkage)
  cm_t <- prep$cm_t
  fm_t <- prep$fm_t
  tol_v <- prep$tol_v

  dirs_run <- if (direction == "both") c("forward", "backward") else direction

  # 2. Straight-line / geodesic multivariate analogue velocity (with optional availability)
  if (!use_barrier_path) {
    ok_c <- if (metric == "box") prep$baseline_support else .fc_complete_climate_rows(cm_t)
    ok_f <- .fc_complete_climate_rows(fm_t)
    keep <- which(ok_c | ok_f)
    if (length(keep) == 0L) stop("No valid climate cells found in `cur`/`fut`.", call. = FALSE)
    xy <- terra::xyFromCell(cur[[1L]], keep)
    x_in <- if (gs$is_lonlat) xy[, 1L] else xy[, 1L] * gs$linear_unit_m
    y_in <- if (gs$is_lonlat) xy[, 2L] else xy[, 2L] * gs$linear_unit_m

    mk_lyr <- function(v, nm) {
      full <- rep(NA_real_, nc_tot)
      full[keep] <- as.numeric(v)
      r <- terra::rast(cur[[1L]]); terra::values(r) <- full; names(r) <- nm; r
    }

    run_dir_geo <- function(dir_name) {
      is_bwd <- identical(dir_name, "backward")
      q_sub <- if (is_bwd) fm_t[keep, , drop = FALSE] else cm_t[keep, , drop = FALSE]
      t_sub <- if (is_bwd) cm_t[keep, , drop = FALSE] else fm_t[keep, , drop = FALSE]
      n_q_valid <- if (is_bwd) sum(ok_f) else sum(ok_c)

      res <- vocc_analogue_v2_cpp(
        q_mat = q_sub, t_mat = t_sub,
        qx = x_in, qy = y_in, tx = x_in, ty = y_in,
        tol = tol_v, metric_code = prep$metric_code,
        reverse_bearing = is_bwd, dt_yr = dt_yr,
        is_lonlat = gs$is_lonlat,
        max_dist_km = if (is.finite(max_dist_km)) as.numeric(max_dist_km) else 1e9,
        compute_availability = isTRUE(return_availability),
        n_threads = nt,
        allow_quadratic = isTRUE(allow_quadratic)
      )

      pfx <- if (direction == "both") if (is_bwd) "bwd_" else "fwd_" else ""
      lyrs <- list(
        mk_lyr(res$velocity_km_yr, paste0(pfx, "velocity_km_yr")),
        mk_lyr(res$dist_km,        paste0(pfx, "dist_km")),
        mk_lyr(res$bearing_deg,    paste0(pfx, "bearing_deg")),
        mk_lyr(as.integer(res$no_analogue), paste0(pfx, "no_analogue"))
      )
      if (isTRUE(return_availability)) {
        mc_out <- res$min_clim_dist
        if (metric == "sigma") mc_out <- .fc_mahal_to_sigma(mc_out, df = ncol(cm_t))
        lyrs <- c(lyrs, list(
          mk_lyr(res$analog_count, paste0(pfx, "analog_count")),
          mk_lyr(mc_out,           paste0(pfx, "min_clim_dist"))
        ))
      }

      n_no_an <- sum(res$no_analogue %in% TRUE)
      na_pct <- if (n_q_valid > 0L) 100.0 * n_no_an / n_q_valid else NA_real_
      fv <- res$velocity_km_yr[is.finite(res$velocity_km_yr)]
      sum_row <- data.frame(
        method = "analogue",
        direction = dir_name,
        metric = metric,
        n_valid = n_q_valid,
        median_vel_km_yr = if (length(fv) > 0L) stats::median(fv) else NA_real_,
        mean_vel_km_yr   = if (length(fv) > 0L) mean(fv) else NA_real_,
        iqr_vel_km_yr    = if (length(fv) > 0L) stats::IQR(fv) else NA_real_,
        no_analogue_pct  = na_pct,
        stringsAsFactors = FALSE
      )
      # Preserve exact v1.0.0 column schema when called with v1.0.0 default arguments
      if (direction == "forward" && metric == "box" && !isTRUE(return_availability)) {
        sum_row <- sum_row[, c("method", "n_valid", "median_vel_km_yr", "mean_vel_km_yr", "iqr_vel_km_yr", "no_analogue_pct")]
      }
      list(raster = terra::rast(lyrs), summary = sum_row, no_analogue_pct = na_pct)
    }

    runs <- lapply(dirs_run, run_dir_geo)
    r_out <- if (length(runs) == 1L) runs[[1L]]$raster else terra::rast(lapply(runs, `[[`, "raster"))
    sum_df <- do.call(rbind, lapply(runs, `[[`, "summary"))
    na_pct_out <- if (length(runs) == 1L) runs[[1L]]$no_analogue_pct else stats::setNames(vapply(runs, `[[`, numeric(1), "no_analogue_pct"), dirs_run)

    return(structure(list(
      raster          = r_out,
      summary         = sum_df,
      no_analogue_pct = na_pct_out,
      metadata        = list(
        method = "analogue", direction = direction, metric = metric,
        cov_source = prep$cov_source, dt_yr = dt_yr, tol = prep$tol_reported,
        max_dist_km = max_dist_km, return_availability = isTRUE(return_availability), n_vars = D,
        cov_mode = cov_mode, whitening = prep$whitening
      )
    ), class = "biodiv_vocc"))
  }

  # 3. Barrier-aware analogue velocity OR Minimum Cumulative Exposure (MCE)
  res_v <- rep(1.0, nc_tot)
  if (!is.null(resistance)) {
    if (!inherits(resistance, "SpatRaster") || terra::nlyr(resistance) != 1L ||
        !terra::compareGeom(cur[[1L]], resistance, lyrs = FALSE, stopOnError = FALSE)) {
      stop("`resistance` must be a single-layer `SpatRaster` aligned to `cur`.", call. = FALSE)
    }
    res_v <- as.numeric(terra::values(resistance, mat = FALSE))
  } else {
    # Respect NA sea/outside-domain cells from baseline & future grids automatically
    ok_land <- stats::complete.cases(cm_t) | stats::complete.cases(fm_t)
    res_v[!ok_land] <- NA_real_
  }
  if (!is.null(barriers)) {
    if (!inherits(barriers, "SpatRaster") || terra::nlyr(barriers) != 1L ||
        !terra::compareGeom(cur[[1L]], barriers, lyrs = FALSE, stopOnError = FALSE)) {
      stop("`barriers` must be a single-layer `SpatRaster` aligned to `cur`.", call. = FALSE)
    }
    bv_raw <- as.numeric(terra::values(barriers, mat = FALSE))
    res_v[is.finite(bv_raw) & bv_raw > 0] <- NA_real_
  }

  trav_t <- switch(traversal_climate,
    baseline = cm_t,
    midpoint = 0.5 * (cm_t + fm_t),
    future   = fm_t
  )
  thermal_raw <- switch(traversal_climate,
    baseline = cm[, 1L],
    midpoint = 0.5 * (cm[, 1L] + fm[, 1L]),
    future   = fm[, 1L]
  )
  sd_th <- stats::sd(thermal_raw[is.finite(thermal_raw) & is.finite(res_v) & res_v > 0])
  if (!is.finite(sd_th) || sd_th <= 0) sd_th <- 1.0

  bin_tol_v <- tol_v
  if (!is.null(n_bins)) {
    nb_i <- as.integer(n_bins)
    if (length(nb_i) != 1L || is.na(nb_i) || nb_i < 2L) stop("`n_bins` must be an integer >= 2.", call. = FALSE)
    ok_q <- stats::complete.cases(cm_t)
    rng_w <- apply(cm_t[ok_q, , drop = FALSE], 2L, function(z) diff(range(z)))
    bin_tol_v <- pmax(1e-6, rng_w / nb_i)
  }

  mk_full <- function(v, nm) {
    r <- terra::rast(cur[[1L]]); terra::values(r) <- as.numeric(v); names(r) <- nm; r
  }

  run_dir_mce <- function(dir_name) {
    is_bwd <- identical(dir_name, "backward")
    q_m <- if (is_bwd) fm_t else cm_t
    t_m <- if (is_bwd) cm_t else fm_t

    res <- vocc_barrier_mce_cpp(
      q_mat = q_m, t_mat = t_m, trav_mat = trav_t,
      thermal_trav = as.numeric(thermal_raw), res_grid = res_v,
      H = gs$H, W = gs$W, dx_row_m = gs$dx_row_m, dy_m = gs$dy_m,
      tol = tol_v, bin_tol = bin_tol_v, metric_code = prep$metric_code,
      mode_mce = (method == "mce"), exact_per_cell = isTRUE(exact_per_cell),
      is_backward = is_bwd, dt_yr = dt_yr,
      max_cost = if (is.finite(max_cost)) as.numeric(max_cost) else 1e18,
      max_dist_km = if (is.finite(max_dist_km)) as.numeric(max_dist_km) else 1e9,
      base_step_cost = as.numeric(base_step_cost),
      warm_penalty = as.numeric(warm_penalty),
      sd_thermal = sd_th,
      n_threads = nt
    )

    pfx <- if (direction == "both") if (is_bwd) "bwd_" else "fwd_" else ""
    if (method == "mce") {
      r_dir <- c(
        mk_full(res$mce,            paste0(pfx, "mce")),
        mk_full(res$path_dist_km,   paste0(pfx, "path_dist_km")),
        mk_full(res$path_vel_km_yr, paste0(pfx, "path_vel_km_yr")),
        mk_full(res$mean_exposure,  paste0(pfx, "mean_exposure")),
        mk_full(as.integer(res$no_analogue), paste0(pfx, "no_analogue"))
      )
    } else {
      r_dir <- c(
        mk_full(res$path_vel_km_yr, paste0(pfx, "velocity_km_yr")),
        mk_full(res$path_dist_km,   paste0(pfx, "dist_km")),
        mk_full(as.integer(res$no_analogue), paste0(pfx, "no_analogue"))
      )
    }

    n_q_valid <- sum(!is.na(res$no_analogue))
    n_no_an <- sum(res$no_analogue %in% TRUE)
    na_pct <- if (n_q_valid > 0L) 100.0 * n_no_an / n_q_valid else NA_real_
    fv <- res$path_vel_km_yr[is.finite(res$path_vel_km_yr)]
    fmce <- res$mce[is.finite(res$mce)]
    sum_row <- data.frame(
      method = method,
      direction = dir_name,
      metric = metric,
      n_valid = n_q_valid,
      median_vel_km_yr = if (length(fv) > 0L) stats::median(fv) else NA_real_,
      mean_vel_km_yr   = if (length(fv) > 0L) mean(fv) else NA_real_,
      iqr_vel_km_yr    = if (length(fv) > 0L) stats::IQR(fv) else NA_real_,
      median_mce       = if (method == "mce" && length(fmce) > 0L) stats::median(fmce) else NA_real_,
      no_analogue_pct  = na_pct,
      stringsAsFactors = FALSE
    )
    list(raster = r_dir, summary = sum_row, no_analogue_pct = na_pct,
         approximate_matches = mk_full(as.integer(res$approximate_match), paste0(pfx, "approximate_match")))
  }

  runs <- lapply(dirs_run, run_dir_mce)
  r_out <- if (length(runs) == 1L) runs[[1L]]$raster else terra::rast(lapply(runs, `[[`, "raster"))
  sum_df <- do.call(rbind, lapply(runs, `[[`, "summary"))
  na_pct_out <- if (length(runs) == 1L) runs[[1L]]$no_analogue_pct else stats::setNames(vapply(runs, `[[`, numeric(1), "no_analogue_pct"), dirs_run)
  approximate <- lapply(runs, `[[`, "approximate_matches")

  structure(list(
    raster          = r_out,
    summary         = sum_df,
    no_analogue_pct = na_pct_out,
    approximate_matches = if (length(approximate) == 1L) approximate[[1L]] else terra::rast(approximate),
    metadata        = list(
      method = method, direction = direction, metric = metric,
      cov_source = prep$cov_source, traversal_climate = traversal_climate,
      exact_per_cell = isTRUE(exact_per_cell), warm_penalty = warm_penalty,
      dt_yr = dt_yr, tol = prep$tol_reported, max_dist_km = max_dist_km,
      max_cost = max_cost, n_vars = D, cov_mode = cov_mode, whitening = prep$whitening
    )
  ), class = "biodiv_vocc")
}
