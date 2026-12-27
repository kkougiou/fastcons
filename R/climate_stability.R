# Staged drop-in export for `fastcons`: `biodiv_climate_stability()`

#' C++17 OpenMP Multi-Slice Climatic Stability (Linear-Rate Variant)
#'
#' Computes long-term climatic stability across a sequence of paleoclimatic or
#' future climate raster slices supporting arbitrary uneven time intervals
#' (e.g., LGM -> Mid-Holocene -> Present, or 2020 -> 2050 -> 2070 -> 2090).
#' Evaluates each variable's mean absolute temporal rate of change
#' \eqn{\bar{r}_{i,v} = \frac{1}{T-1}\sum_{k=1}^{T-1}|x_{i,v,k+1} - x_{i,v,k}| / \Delta t_k},
#' transforms each variable linearly to `[0, 1]` stability via
#' \eqn{1 - \mathrm{minmax}(\bar{r}_{i,v})} (or inverted empirical rank), and
#' combines across variables via rescaled multiplicative product, geometric
#' mean (resistant to single-variable zero collapse), or arithmetic mean.
#' Output `$stability` plugs directly into [biodiv_refugia_index()].
#'
#' @details
#' **Relationship to `climateStability` (Owens & Guralnick, 2019):** This
#' function implements a distinct linear-rate stability transform, not a
#' numerical replica of `climateStability`. Specifically, `fastcons` averages
#' interval-wise absolute changes per unit time and applies linear min-max
#' inversion `1 - (r - min(r)) / (max(r) - min(r))` (assigning `1.0` when all
#' finite cells share equal deviation), whereas `climateStability` sums
#' interval standard deviations per unit time divided by total duration and
#' rescales the reciprocal deviation (`1 / dev`). Cells missing any slice for a
#' variable yield `NA` for that variable, and multi-variable combination
#' evaluates strictly over cells complete across all variables.
#'
#' @param slices Either a `list` of `T >= 2` aligned `terra::SpatRaster` objects
#'   with matching layer names (`P >= 1` climate variables per slice), or a
#'   single multi-layer `SpatRaster` (`T >= 2` layers representing one variable
#'   across `T` slices).
#' @param times Optional strictly monotonic (increasing or decreasing) numeric
#'   vector of length `T` giving time stamps (e.g., `c(-21000, -14000, -6000, 0)`
#'   or `c(21, 14, 6, 0)`). Defaults to uniform unit steps `seq_len(T)`.
#' @param scale_method Standardization before inversion: `"minmax"` (default;
#'   linear `1 - minmax(deviation)` transform) or `"rank"` (outlier-resistant
#'   inverted empirical percentile rank).
#' @param combine Cross-variable aggregation: `"product"` (default; `[0, 1]`
#'   min-max-rescaled multiplicative product across per-variable stability
#'   layers), `"geometric"` (zero-floor geometric mean), or `"mean"`
#'   (arithmetic mean).
#' @param zero_floor Positive numeric floor used by `combine = "geometric"`
#'   (default `1e-6`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"biodiv_climate_stability"` with `$stability`
#'   (single-layer `SpatRaster`), `$per_variable` (`SpatRaster`), `$deviation`
#'   (`SpatRaster`), `$summary` (`data.frame`), and `$metadata`.
#' @references
#' Owens, H. L. & Guralnick, R. (2019). climateStability: An R package to
#' estimate climate stability from time-slice climatologies. *Biodiversity
#' Informatics*, 14, 8-13. <https://doi.org/10.17161/bi.v14i0.9786>.
#' (Conceptual reference; `fastcons` uses a linear `1 - minmax(deviation)`
#' transform instead of `climateStability`'s reciprocal-deviation rescaling.)
#' @export
biodiv_climate_stability <- function(
  slices,
  times = NULL,
  scale_method = c("minmax", "rank"),
  combine = c("product", "geometric", "mean"),
  zero_floor = 1e-6,
  n_threads = 1L
) {
  scale_method <- match.arg(scale_method)
  combine <- match.arg(combine)
  if (
    !is.numeric(zero_floor) || length(zero_floor) != 1L || !is.finite(zero_floor) || zero_floor <= 0
  ) {
    stop("`zero_floor` must be a single strictly positive finite number.", call. = FALSE)
  }
  nt <- .fc_resolve_threads(n_threads)

  # Normalize slices to list of aligned SpatRasters
  if (inherits(slices, "SpatRaster")) {
    T_n <- terra::nlyr(slices)
    if (T_n < 2L) {
      stop("`slices` SpatRaster must contain at least 2 time-slice layers.", call. = FALSE)
    }
    r_list <- lapply(seq_len(T_n), function(k) {
      rk <- slices[[k]]
      names(rk) <- "var1"
      rk
    })
    vnames <- "var1"
  } else if (
    is.list(slices) &&
      length(slices) >= 2L &&
      all(vapply(slices, inherits, logical(1), "SpatRaster"))
  ) {
    T_n <- length(slices)
    r0 <- slices[[1L]]
    P0 <- terra::nlyr(r0)
    if (P0 < 1L) {
      stop("Each slice must contain at least one layer.", call. = FALSE)
    }
    vnames <- names(r0)
    if (is.null(vnames) || any(!nzchar(vnames))) {
      vnames <- paste0("var", seq_len(P0))
    }
    r_list <- vector("list", T_n)
    r_list[[1L]] <- r0
    for (t in 2:T_n) {
      rt <- slices[[t]]
      if (!terra::compareGeom(r0[[1L]], rt[[1L]], lyrs = FALSE, stopOnError = FALSE)) {
        stop(sprintf("Slice %d geometry does not match slice 1.", t), call. = FALSE)
      }
      if (terra::nlyr(rt) != P0) {
        stop(sprintf("Slice %d has %d layers, expected %d.", t, terra::nlyr(rt), P0), call. = FALSE)
      }
      if (!is.null(names(rt)) && all(vnames %in% names(rt))) {
        rt <- rt[[vnames]]
      }
      r_list[[t]] <- rt
    }
  } else {
    stop(
      "`slices` must be a multi-layer `SpatRaster` or a list of >= 2 aligned `SpatRaster` objects.",
      call. = FALSE
    )
  }

  if (is.null(times)) {
    times <- seq_len(T_n)
  } else {
    times <- as.numeric(times)
    if (length(times) != T_n || any(!is.finite(times))) {
      stop(sprintf("`times` must be a finite numeric vector of length %d.", T_n), call. = FALSE)
    }
    diffs <- diff(times)
    if (!(all(diffs > 0) || all(diffs < 0))) {
      stop(
        "`times` must be strictly monotonic (all increasing or all decreasing) with no duplicate stamps.",
        call. = FALSE
      )
    }
  }
  dt_vec <- abs(diff(times))

  slice_mats <- lapply(r_list, function(rk) {
    m <- terra::values(rk, mat = TRUE)
    storage.mode(m) <- "double"
    m
  })

  dev_mat <- climate_deviation_rate_cpp(slice_mats, dt_vec = dt_vec, n_threads = nt)
  colnames(dev_mat) <- vnames
  N <- nrow(dev_mat)
  P <- ncol(dev_mat)

  rescale_01 <- function(v) {
    out <- rep(NA_real_, length(v))
    ok <- is.finite(v)
    if (!any(ok)) {
      return(out)
    }
    rng <- range(v[ok])
    out[ok] <- if (rng[2L] > rng[1L]) (v[ok] - rng[1L]) / (rng[2L] - rng[1L]) else 1.0
    out
  }

  stab_mat <- matrix(NA_real_, nrow = N, ncol = P, dimnames = list(NULL, vnames))
  for (j in seq_len(P)) {
    dv <- dev_mat[, j]
    ok <- is.finite(dv)
    n_ok <- sum(ok)
    if (n_ok == 0L) {
      next
    }
    if (scale_method == "minmax") {
      rng <- range(dv[ok])
      s <- if (rng[2L] > rng[1L]) 1.0 - (dv[ok] - rng[1L]) / (rng[2L] - rng[1L]) else rep(1.0, n_ok)
    } else {
      if (n_ok == 1L) {
        s <- 1.0
      } else {
        rk <- rank(dv[ok], ties.method = "average")
        s <- 1.0 - (rk - 1.0) / (n_ok - 1.0)
      }
    }
    stab_mat[ok, j] <- s
  }

  ok_all <- stats::complete.cases(stab_mat)
  comb <- rep(NA_real_, N)
  if (any(ok_all)) {
    sm_ok <- stab_mat[ok_all, , drop = FALSE]
    if (P == 1L) {
      comb[ok_all] <- sm_ok[, 1L]
    } else if (combine == "product") {
      raw_p <- apply(sm_ok, 1L, prod)
      comb[ok_all] <- rescale_01(raw_p)
    } else if (combine == "geometric") {
      raw_g <- exp(rowMeans(log(pmax(sm_ok, zero_floor))))
      comb[ok_all] <- if (scale_method == "minmax") rescale_01(raw_g) else raw_g
    } else {
      comb[ok_all] <- rowMeans(sm_ok)
    }
  }

  r_tmpl <- r_list[[1L]][[1L]]
  mk_r <- function(v, nm) {
    r <- terra::rast(r_tmpl)
    terra::values(r) <- as.numeric(v)
    names(r) <- nm
    r
  }
  r_stab <- mk_r(comb, "climate_stability")
  r_perv <- terra::rast(lapply(seq_len(P), function(j) {
    mk_r(stab_mat[, j], paste0("stab_", vnames[j]))
  }))
  r_dev <- terra::rast(lapply(seq_len(P), function(j) {
    mk_r(dev_mat[, j], paste0("dev_", vnames[j]))
  }))

  fin_c <- comb[is.finite(comb)]
  sum_df <- data.frame(
    n_slices = T_n,
    n_vars = P,
    n_valid_cells = length(fin_c),
    scale_method = scale_method,
    combine = combine,
    median_stability = if (length(fin_c) > 0L) stats::median(fin_c) else NA_real_,
    mean_stability = if (length(fin_c) > 0L) mean(fin_c) else NA_real_,
    iqr_stability = if (length(fin_c) > 0L) stats::IQR(fin_c) else NA_real_,
    stringsAsFactors = FALSE
  )

  out_obj <- structure(
    list(
      stability = r_stab,
      per_variable = r_perv,
      deviation = r_dev,
      summary = sum_df,
      metadata = list(
        times = times,
        dt = dt_vec,
        vars = vnames,
        scale_method = scale_method,
        combine = combine,
        zero_floor = zero_floor,
        transform = "linear_rate_1_minus_minmax"
      )
    ),
    class = "biodiv_climate_stability"
  )
  .fc_attach_meta(
    out_obj,
    function_name = "biodiv_climate_stability",
    n_threads = nt,
    parity_ref = "Owens & Guralnick (2019) linear-rate variant",
    extra = list(scale_method = scale_method, combine = combine)
  )
}

#' @export
print.biodiv_climate_stability <- function(x, ...) {
  s <- x$summary
  cat(sprintf(
    "<biodiv_climate_stability> %d slices x %d vars (%s/%s) | median=%.3f (IQR=%.3f)\n",
    s$n_slices,
    s$n_vars,
    s$scale_method,
    s$combine,
    s$median_stability,
    s$iqr_stability
  ))
  invisible(x)
}
