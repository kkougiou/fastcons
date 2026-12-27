#' Composite Climate-Biodiversity Refugia Index
#'
#' Combines arbitrary biodiversity, turnover-stability, climate-velocity, and
#' connectivity layers into a standardized `[0, 1]` multi-criteria refugia index
#' using outlier-resistant percentile-rank or min-max scaling with configurable
#' polarity (`direction = +1` for positive indicators such as `SR`/`PE`/`dPC`,
#' `-1` for stress/instability indicators such as `gVoCC`/`TBD`) and normalized
#' weights.
#'
#' @param layers Either a named list of aligned single-layer `terra::SpatRaster`s,
#'   a multi-layer `terra::SpatRaster`, or a named list/`data.frame` of equal-length
#'   numeric vectors.
#' @param weights Optional positive numeric weight vector (same length as
#'   `layers`, auto-normalized to sum to 1; defaults to equal weights).
#' @param direction Optional numeric vector of `+1` (higher = better refugium)
#'   or `-1` (lower = better refugium, inverted to `1 - s` after scaling).
#'   Defaults to `+1` for every layer.
#' @param method Standardization method: `"rank"` (default; empirical percentile
#'   rank in `[0, 1]`, invariant to monotonic skew/outliers) or `"minmax"`
#'   (linear min-max scaling to `[0, 1]`).
#' @param na_rm Logical; if `FALSE` (default), cells missing any component layer
#'   return `NA`; if `TRUE`, renormalizes weights across available finite layers
#'   per cell.
#'
#' @return An object of class `"biodiv_refugia"` with `$index` (`SpatRaster` or
#'   numeric vector in `[0, 1]`), `$components` (standardized layers),
#'   `$weights`, `$direction`, and `$metadata`.
#' @references
#' Keppel, G., Van Niel, K. P., Wardell-Johnson, G. W., Yates, C. J., Byrne, M.,
#' Mucina, L., Schut, A. G. T., Hopper, S. D. & Franklin, S. E. (2012). Refugia:
#' identifying and understanding safe havens for biodiversity under climate
#' change. *Global Ecology and Biogeography*, 21(4), 393-404.
#' <https://doi.org/10.1111/j.1466-8238.2011.00686.x>.
#'
#' Michalak, J. L., Lawler, J. J., Roberts, D. R. & Carroll, C. (2018).
#' Distribution and protection of climatic refugia in North America.
#' *Conservation Biology*, 32(6), 1414-1425.
#' <https://doi.org/10.1111/cobi.13130>.
#' @examples
#' df <- data.frame(sr = c(2, 5, 8, 12), vocc = c(4.0, 2.5, 1.0, 0.2))
#' ref <- biodiv_refugia_index(df, direction = c(1, -1))
#' ref$index
#' @export
biodiv_refugia_index <- function(layers,
                                 weights = NULL,
                                 direction = NULL,
                                 method = c("rank", "minmax"),
                                 na_rm = FALSE) {
  method <- match.arg(method)
  is_rast <- FALSE
  r_tmpl <- NULL

  if (inherits(layers, "SpatRaster")) {
    is_rast <- TRUE
    r_tmpl <- layers[[1L]]
    lnames <- names(layers)
    vals_mat <- terra::values(layers, mat = TRUE)
  } else if (is.list(layers) && length(layers) >= 1L && inherits(layers[[1L]], "SpatRaster")) {
    is_rast <- TRUE
    r_tmpl <- layers[[1L]][[1L]]
    lnames <- names(layers)
    if (is.null(lnames) || any(!nzchar(lnames))) lnames <- paste0("L", seq_along(layers))
    stk <- terra::rast(unname(lapply(layers, function(r) r[[1L]])))
    vals_mat <- terra::values(stk, mat = TRUE)
  } else {
    df <- as.data.frame(layers)
    lnames <- names(df)
    vals_mat <- as.matrix(df)
  }
  storage.mode(vals_mat) <- "double"
  K <- ncol(vals_mat)
  N <- nrow(vals_mat)
  if (K == 0L || N == 0L) stop("`layers` must contain at least one non-empty layer.", call. = FALSE)
  colnames(vals_mat) <- lnames

  w <- if (is.null(weights)) rep(1.0 / K, K) else as.numeric(weights)
  if (length(w) != K || any(!is.finite(w) | w < 0) || sum(w) <= 0) {
    stop("`weights` must be non-negative finite numbers matching `layers` with positive sum.", call. = FALSE)
  }
  w <- w / sum(w)
  names(w) <- lnames

  dir_v <- if (is.null(direction)) rep(1.0, K) else as.numeric(direction)
  if (length(dir_v) == 1L) dir_v <- rep(dir_v, K)
  if (length(dir_v) != K || any(!(dir_v %in% c(-1, 1)))) {
    stop("`direction` entries must be +1 or -1.", call. = FALSE)
  }
  names(dir_v) <- lnames

  std_mat <- matrix(NA_real_, nrow = N, ncol = K, dimnames = list(NULL, lnames))
  for (j in seq_len(K)) {
    v <- vals_mat[, j]
    ok <- is.finite(v)
    n_ok <- sum(ok)
    if (n_ok == 0L) next
    if (method == "rank") {
      if (n_ok == 1L) {
        s <- rep(0.5, n_ok)
      } else {
        rk <- rank(v[ok], ties.method = "average")
        s <- (rk - 1.0) / (n_ok - 1.0)
      }
    } else {
      rng <- range(v[ok])
      s <- if (rng[2L] > rng[1L]) (v[ok] - rng[1L]) / (rng[2L] - rng[1L]) else rep(0.5, n_ok)
    }
    if (dir_v[j] < 0) s <- 1.0 - s
    std_mat[ok, j] <- s
  }

  idx_v <- rep(NA_real_, N)
  if (!isTRUE(na_rm)) {
    ok_all <- stats::complete.cases(std_mat)
    if (any(ok_all)) idx_v[ok_all] <- as.numeric(std_mat[ok_all, , drop = FALSE] %*% w)
  } else {
    num <- numeric(N); den <- numeric(N)
    for (j in seq_len(K)) {
      ok <- is.finite(std_mat[, j])
      num[ok] <- num[ok] + w[j] * std_mat[ok, j]
      den[ok] <- den[ok] + w[j]
    }
    has <- den > 0
    idx_v[has] <- num[has] / den[has]
  }

  if (is_rast) {
    r_idx <- terra::rast(r_tmpl); terra::values(r_idx) <- idx_v; names(r_idx) <- "refugia_index"
    r_cmp <- terra::rast(lapply(seq_len(K), function(j) {
      rj <- terra::rast(r_tmpl); terra::values(rj) <- std_mat[, j]; names(rj) <- lnames[j]; rj
    }))
    return(structure(list(
      index = r_idx, components = r_cmp, weights = w, direction = dir_v,
      metadata = list(method = method, na_rm = isTRUE(na_rm), layers = lnames)
    ), class = "biodiv_refugia"))
  }

  structure(list(
    index = idx_v, components = as.data.frame(std_mat), weights = w, direction = dir_v,
    metadata = list(method = method, na_rm = isTRUE(na_rm), layers = lnames)
  ), class = "biodiv_refugia")
}

#' @export
print.biodiv_refugia <- function(x, ...) {
  v <- if (inherits(x$index, "SpatRaster")) terra::values(x$index, mat = FALSE) else x$index
  cat(sprintf("<biodiv_refugia> %d layers (%s) | median=%.3f (IQR=%.3f)\n",
              length(x$weights), x$metadata$method,
              stats::median(v, na.rm = TRUE), stats::IQR(v, na.rm = TRUE)))
  invisible(x)
}

#' @export
summary.biodiv_refugia <- function(object, ...) {
  v <- if (inherits(object$index, "SpatRaster")) {
    as.numeric(terra::values(object$index[[1L]], mat = FALSE))
  } else {
    as.numeric(object$index)
  }
  fin <- v[is.finite(v)]
  data.frame(
    layer     = names(object$weights),
    weight    = as.numeric(object$weights),
    direction = as.numeric(object$direction),
    method    = as.character(object$metadata$method)[1L],
    na_rm     = isTRUE(object$metadata$na_rm),
    n_valid   = length(fin),
    median    = if (length(fin) > 0L) stats::median(fin) else NA_real_,
    iqr       = if (length(fin) > 0L) stats::IQR(fin) else NA_real_,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}
