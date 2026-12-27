# Provenance: .fc_fair_proportion_ed copied from fastbiodiv@63b61f4 R/iucn_edge.R:1-17 (retained in fastbiodiv for biodiv_rsr).
# Internal O(n_edges) compiled C++17 exact Fair-Proportion Evolutionary Distinctiveness (Isaac et al. 2007)
.fc_fair_proportion_ed <- function(tree) {
  if (!inherits(tree, "phylo")) stop("`tree` must be an `ape::phylo` object.", call. = FALSE)
  if (is.null(tree$edge.length) || any(!is.finite(tree$edge.length)) || any(tree$edge.length < 0)) {
    stop("`tree` must have finite non-negative branch lengths.", call. = FALSE)
  }
  nt <- length(tree$tip.label)
  nn <- as.integer(tree$Nnode)
  ed_tips <- fair_proportion_ed_cpp(
    parent0 = as.integer(tree$edge[, 1L] - 1L),
    child0 = as.integer(tree$edge[, 2L] - 1L),
    edge_len = as.numeric(tree$edge.length),
    n_tips = as.integer(nt),
    n_nodes = nn
  )
  stats::setNames(ed_tips, tree$tip.label)
}

# Internal O(V + E) compiled C++17 exact Gumbs et al. (2023) ED2 calculator (division-free)
.fc_edge2_ed2 <- function(tree, p_ext_named) {
  if (!inherits(tree, "phylo")) stop("`tree` must be an `ape::phylo` object.", call. = FALSE)
  if (is.null(tree$edge.length) || any(!is.finite(tree$edge.length)) || any(tree$edge.length < 0)) {
    stop("`tree` must have finite non-negative branch lengths.", call. = FALSE)
  }
  nt <- length(tree$tip.label)
  nn <- as.integer(tree$Nnode)
  p_vec <- as.numeric(p_ext_named[tree$tip.label])
  if (length(p_vec) != nt || any(!is.finite(p_vec)) || any(p_vec < 0 | p_vec > 1)) {
    stop("`p_ext` must supply finite extinction probabilities in [0, 1] for every tip in `tree`.", call. = FALSE)
  }
  ed2_tips <- edge2_ed2_cpp(
    parent0  = as.integer(tree$edge[, 1L] - 1L),
    child0   = as.integer(tree$edge[, 2L] - 1L),
    edge_len = as.numeric(tree$edge.length),
    p_ext    = p_vec,
    n_tips   = as.integer(nt),
    n_nodes  = nn
  )
  stats::setNames(ed2_tips, tree$tip.label)
}

# Local uniform-quintile monotone Fritsch-Carlson spline GE2 uncertainty sampler.
# Anchored at the five Gumbs et al. (2023) category medians (0.97 / 2^k:
# LC=0.060625, NT=0.12125, VU=0.2425, EN=0.485, CR=0.97) with locally chosen
# boundary knots 0.0001 and 0.9999 (DD/NE draw across [0, 1] with median VU=0.2425;
# EW/EX fixed at 1.0). Distinct from the original GE.2.calc quartic rank-thinning script.
.fc_ge2_medians <- function() {
  c(LC = 0.060625, NT = 0.12125, VU = 0.2425, EN = 0.485, CR = 0.97,
    DD = 0.2425, NE = 0.2425, EW = 1.0, EX = 1.0)
}

.fc_ge2_curve <- function() {
  stats::splinefun(
    x = c(0.0, 0.1, 0.3, 0.5, 0.7, 0.9, 1.0),
    y = c(0.0001, 0.060625, 0.12125, 0.2425, 0.485, 0.97, 0.9999),
    method = "monoH.FC"
  )
}

.fc_draw_ge2_matrix <- function(cats, n_draws, seed, unlisted_pext = 0.060625) {
  curve_fn <- .fc_ge2_curve()
  bounds <- list(
    LC = c(0.0, 0.2),
    NT = c(0.2, 0.4),
    VU = c(0.4, 0.6),
    EN = c(0.6, 0.8),
    CR = c(0.8, 1.0),
    DD = c(0.0, 1.0),
    NE = c(0.0, 1.0)
  )
  n_sp <- length(cats)
  .fc_with_seed(seed, {
    out <- matrix(as.numeric(unlisted_pext), nrow = n_sp, ncol = n_draws)
    for (ct in names(bounds)) {
      idx <- which(cats == ct)
      if (!length(idx)) next
      lo <- bounds[[ct]][1L]
      hi <- bounds[[ct]][2L]
      u <- stats::runif(length(idx) * n_draws, min = lo, max = hi)
      p <- pmin(1.0, pmax(0.0, curve_fn(u)))
      out[idx, ] <- matrix(p, nrow = length(idx), ncol = n_draws)
    }
    ext_idx <- which(cats %in% c("EW", "EX"))
    if (length(ext_idx)) out[ext_idx, ] <- 1.0
    out
  })
}

#' Preliminary Conditional IUCN Criterion B Screening (EOO, AOO & Location Proxy)
#'
#' Evaluates preliminary conditional IUCN Red List Criterion B metrics (Extent
#' of Occurrence `EOO`, Area of Occupancy `AOO`, and grid-cell location proxy)
#' using a built-in per-species local Lambert Azimuthal Equal-Area (`LAEA`)
#' projection centered on each species' geographic centroid (falling back to a
#' centroid-parallel cylindrical equal-area projection for near-antipodal
#' global spans) powered by `sf`. This preserves exact equal area while
#' eliminating high-latitude aspect-ratio distortion in `2 km x 2 km` AOO grid
#' cells, and enforces IUCN Red List Guidelines v16 (`EOO_eff = pmax(EOO, AOO)`
#' and compliant `"NT"` category strings without criteria suffixes).
#'
#' @param occ Occurrence `data.frame` with species and coordinate columns.
#' @param species Name of species column (default `"species"`).
#' @param lon,lat Names of coordinate columns (default `"lon"`, `"lat"`).
#' @param crs_in EPSG/WKT CRS of input coordinates (default `4326`).
#' @param aoo_km Side length of AOO grid cells in km (default `2`, i.e., 4 km^2).
#' @param loc_km Side length of rapid-screening location proxy grid in km
#'   (default `10`).
#' @param n_aoo_shifts Number of deterministic origin shifts for minimum-AOO
#'   grid placement in `"builtin"` mode (default `10L`).
#' @param method `"builtin"` (default, local equal-area LAEA implementation via
#'   `sf`, with centroid-parallel cylindrical equal-area fallback for global
#'   spans). `"ConR"` was retired in `fastbiodiv 0.5.0` because `ConR` is
#'   archived on CRAN and raises an explicit error instead of silently
#'   substituting `"builtin"`.
#' @param decline Continuing-decline assumption for conditional Criterion B
#'   (`"Decreasing"`, default; or `"Stable"` -> `"LC"`).
#' @param seed Deterministic integer seed (default `1234L`).
#'
#' @return A `data.frame` of per-species `N_Occ`, `EOO_km2`, `AOO_km2`,
#'   `EOO_eff_km2`, `Locations_Proxy`, `Prelim_Cond_CritB_Cat`, and
#'   `Prelim_Cond_CritB_Code`.
#' @references
#' IUCN Standards and Petitions Committee (2024). *Guidelines for Using the
#' IUCN Red List Categories and Criteria*, Version 16. Prepared by the Standards
#' and Petitions Committee.
#' <https://www.iucnredlist.org/documents/RedListGuidelines.pdf>.
#'
#' Dauby, G., Stévart, T., Droissart, V., Cosiaux, A., Deblauwe, V.,
#' Simo-Droissart, M., Sosef, M. S. M., Lowry, P. P., Schatz, G. E., Gereau,
#' R. E. & Couvreur, T. L. P. (2017). ConR: An R package to assist large-scale
#' multispecies preliminary conservation assessments using distribution data.
#' *Ecology and Evolution*, 7(24), 11292-11303.
#' <https://doi.org/10.1002/ece3.3704>.
#' @examples
#' occ <- data.frame(
#'   species = c("SpA", "SpA", "SpA", "SpA"),
#'   lon = c(22.1, 22.2, 22.3, 22.15),
#'   lat = c(37.0, 37.1, 37.05, 37.12)
#' )
#' biodiv_iucn_critb(occ, n_aoo_shifts = 4L)
#' @export
biodiv_iucn_critb <- function(occ,
                              species = "species",
                              lon = "lon",
                              lat = "lat",
                              crs_in = 4326,
                              aoo_km = 2,
                              loc_km = 10,
                              n_aoo_shifts = 10L,
                              method = c("builtin", "ConR"),
                              decline = c("Decreasing", "Stable"),
                              seed = 1234L) {
  method  <- match.arg(method)
  decline <- match.arg(decline)

  if (method == "ConR") {
    stop(
      "`method = 'ConR'` was retired in fastbiodiv 0.5.0 because `ConR` is archived on CRAN (retired `rgdal`/`rgeos` dependencies). Use the default `method = 'builtin'` equal-area LAEA implementation instead.",
      call. = FALSE
    )
  }

  if (!is.data.frame(occ)) stop("`occ` must be a `data.frame`.", call. = FALSE)
  if (!is.numeric(aoo_km) || length(aoo_km) != 1L || !is.finite(aoo_km) || aoo_km <= 0) {
    stop("`aoo_km` must be a single strictly positive finite number.", call. = FALSE)
  }
  if (!is.numeric(loc_km) || length(loc_km) != 1L || !is.finite(loc_km) || loc_km <= 0) {
    stop("`loc_km` must be a single strictly positive finite number.", call. = FALSE)
  }
  if (!is.numeric(n_aoo_shifts) || length(n_aoo_shifts) != 1L || !is.finite(n_aoo_shifts) ||
      n_aoo_shifts < 1 || n_aoo_shifts != floor(n_aoo_shifts)) {
    stop("`n_aoo_shifts` must be a single positive integer.", call. = FALSE)
  }
  if (!(lon %in% names(occ)) && "x" %in% names(occ)) lon <- "x"
  if (!(lat %in% names(occ)) && "y" %in% names(occ)) lat <- "y"
  req <- c(species, lon, lat)
  miss <- setdiff(req, names(occ))
  if (length(miss) > 0L) stop(sprintf("`occ` missing column(s): %s", paste(miss, collapse = ", ")), call. = FALSE)

  df <- occ[!is.na(occ[[species]]) & is.finite(occ[[lon]]) & is.finite(occ[[lat]]), req, drop = FALSE]
  names(df) <- c("tax", "ddlon", "ddlat")
  df$tax <- as.character(df$tax)
  df <- df[!duplicated(df), , drop = FALSE]
  df <- df[order(df$tax, df$ddlon, df$ddlat), , drop = FALSE]

  if (nrow(df) == 0L) {
    return(.fc_attach_meta(
      data.frame(
        species                = character(0),
        N_Occ                  = integer(0),
        EOO_km2                = numeric(0),
        AOO_km2                = numeric(0),
        EOO_eff_km2            = numeric(0),
        Locations_Proxy        = integer(0),
        Prelim_Cond_CritB_Cat  = character(0),
        Prelim_Cond_CritB_Code = character(0),
        stringsAsFactors       = FALSE
      ),
      function_name = "biodiv_iucn_critb",
      multi_tree    = FALSE,
      n_trees       = 0L,
      n_threads     = 1L,
      seed          = as.integer(seed),
      parity_ref    = "IUCN Red List Guidelines v16"
    ))
  }

  # Project occurrences per species to a local equal-area LAEA grid centered on
  # the species' geographic centroid so 2 km x 2 km AOO cells remain isotropic
  # across latitudes (preventing equatorial CEA aspect distortion).
  pts_sf <- sf::st_as_sf(df, coords = c("ddlon", "ddlat"), crs = crs_in)
  pts_ll <- sf::st_transform(pts_sf, 4326)
  ll_mat <- sf::st_coordinates(pts_ll)
  df$lon_wgs <- ll_mat[, 1L]
  df$lat_wgs <- ll_mat[, 2L]

  aoo_m <- aoo_km * 1000.0
  loc_m <- loc_km * 1000.0
  shifts <- .fc_with_seed(seed, list(
    ox = c(0.5 * aoo_m, stats::runif(max(0L, as.integer(n_aoo_shifts) - 1L), 0, aoo_m)),
    oy = c(0.5 * aoo_m, stats::runif(max(0L, as.integer(n_aoo_shifts) - 1L), 0, aoo_m))
  ))
  ox <- shifts$ox
  oy <- shifts$oy

  cat_rank <- c(LC = 0L, NT = 1L, VU = 2L, EN = 3L, CR = 4L)
  rank_cat <- names(cat_rank)

  sp_u <- unique(df$tax)
  rows <- vector("list", length(sp_u))
  for (i in seq_along(sp_u)) {
    idx_sp <- which(df$tax == sp_u[i])
    sub <- df[idx_sp, , drop = FALSE]
    n_occ <- nrow(sub)

    # Circular-mean longitude and bounded mean latitude for local LAEA centroid
    lon_rad <- sub$lon_wgs * pi / 180.0
    lat_rad <- sub$lat_wgs * pi / 180.0
    mx_c <- mean(cos(lat_rad) * cos(lon_rad))
    my_c <- mean(cos(lat_rad) * sin(lon_rad))
    mz_c <- mean(sin(lat_rad))
    r_len <- sqrt(mx_c * mx_c + my_c * my_c + mz_c * mz_c)
    if (is.finite(r_len) && r_len > 1e-6) {
      lon0 <- atan2(my_c, mx_c) * 180.0 / pi
      lat0 <- atan2(mz_c, sqrt(mx_c * mx_c + my_c * my_c)) * 180.0 / pi
    } else {
      lon0 <- mean(sub$lon_wgs)
      lat0 <- mean(sub$lat_wgs)
    }
    lat0 <- max(-89.9, min(89.9, lat0))
    # Angular distance from centroid to detect near-antipodal global distributions
    cos_ang <- sin(lat_rad) * sin(lat0 * pi / 180.0) +
      cos(lat_rad) * cos(lat0 * pi / 180.0) * cos(lon_rad - lon0 * pi / 180.0)
    max_ang_deg <- max(acos(pmin(1.0, pmax(-1.0, cos_ang))) * 180.0 / pi)

    local_crs <- if (is.finite(max_ang_deg) && max_ang_deg < 170.0) {
      sprintf("+proj=laea +lat_0=%.6f +lon_0=%.6f +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs",
              lat0, lon0)
    } else {
      sprintf("+proj=cea +lat_ts=%.6f +lon_0=%.6f +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs",
              max(-80.0, min(80.0, lat0)), lon0)
    }
    xy_m <- sf::st_coordinates(sf::st_transform(pts_ll[idx_sp, , drop = FALSE], local_crs))
    xm <- xy_m[, 1L]
    ym <- xy_m[, 2L]

    # Convex hull EOO (km^2) via exact shoelace formula
    eoo_km2 <- NA_real_
    if (n_occ >= 3L) {
      ch <- grDevices::chull(xm, ym)
      if (length(ch) >= 3L) {
        hx <- xm[ch]; hy <- ym[ch]
        hx2 <- c(hx[-1L], hx[1L]); hy2 <- c(hy[-1L], hy[1L])
        eoo_km2 <- 0.5 * abs(sum(hx * hy2 - hx2 * hy)) / 1e6
      }
    }

    # Minimum occupied cells across deterministic AOO grid shifts
    min_cells <- Inf
    for (s in seq_along(ox)) {
      gx <- floor((xm + ox[s]) / aoo_m)
      gy <- floor((ym + oy[s]) / aoo_m)
      nc <- length(unique(paste(gx, gy, sep = "_")))
      if (nc < min_cells) min_cells <- nc
    }
    aoo_km2 <- min_cells * (aoo_km^2)
    eoo_eff <- if (is.na(eoo_km2) || eoo_km2 < aoo_km2) aoo_km2 else eoo_km2

    # Centroid-centered fixed-grid location proxy (prevents LAEA (0,0) origin split)
    lx <- floor((xm + 0.5 * loc_m) / loc_m)
    ly <- floor((ym + 0.5 * loc_m) / loc_m)
    n_loc <- length(unique(paste(lx, ly, sep = "_")))

    if (decline != "Decreasing") {
      cat_b <- "LC"; code_b <- "LC"
    } else {
      b1 <- if (eoo_eff < 100 && n_loc <= 1L) "CR"
            else if (eoo_eff < 5000 && n_loc <= 5L) "EN"
            else if (eoo_eff < 20000 && n_loc <= 10L) "VU"
            else if (eoo_eff < 30000 && n_loc <= 15L) "NT"
            else "LC"
      b2 <- if (aoo_km2 < 10 && n_loc <= 1L) "CR"
            else if (aoo_km2 < 500 && n_loc <= 5L) "EN"
            else if (aoo_km2 < 2000 && n_loc <= 10L) "VU"
            else if (aoo_km2 < 3000 && n_loc <= 15L) "NT"
            else "LC"
      r1 <- cat_rank[[b1]]; r2 <- cat_rank[[b2]]
      rmax <- max(r1, r2)
      cat_b <- rank_cat[rmax + 1L]
      # IUCN Red List Guidelines v16: only threatened categories (VU, EN, CR) carry
      # formal criteria strings; LC and NT never carry B1/B2 suffixes.
      code_b <- if (rmax <= 1L) cat_b
                else if (r1 == rmax && r2 == rmax) paste0(cat_b, " B1ab(iii)+B2ab(iii)")
                else if (r1 == rmax) paste0(cat_b, " B1ab(iii)")
                else paste0(cat_b, " B2ab(iii)")
    }

    rows[[i]] <- data.frame(
      species                = sp_u[i],
      N_Occ                  = n_occ,
      EOO_km2                = eoo_km2,
      AOO_km2                = aoo_km2,
      EOO_eff_km2            = eoo_eff,
      Locations_Proxy        = as.integer(n_loc),
      Prelim_Cond_CritB_Cat  = cat_b,
      Prelim_Cond_CritB_Code = code_b,
      stringsAsFactors       = FALSE
    )
  }
  .fc_attach_meta(
    do.call(rbind, rows),
    function_name = "biodiv_iucn_critb",
    multi_tree    = FALSE,
    n_trees       = 0L,
    n_threads     = 1L,
    seed          = as.integer(seed),
    parity_ref    = "IUCN Red List Guidelines v16"
  )
}

#' Projected Suitability-Reduction Risk Bands (IUCN Guidelines v16 Threshold Reference)
#'
#' Maps projected percentage habitat/suitability loss (`PercLoss` or `-SRC`) to
#' screening bands aligned with IUCN Guidelines v16 Criterion A percentage
#' thresholds (`CR`, `EN`, `VU`, `NT`, `LC`). Explicitly flags `100%` projected
#' suitability loss as `"CR (100% loss)"` (`zero_suitability_flag = TRUE`) and
#' NEVER assigns `"EX"`.
#'
#' @details
#' Projected percentage loss of modelled habitat suitability is a scenario-based
#' exposure screening indicator, **not** a formal IUCN Red List assessment. Formal
#' Red List listings require generation-length demographic/population-size
#' evidence, evaluation across Criteria A–E, and expert review.
#'
#' @param src_df A `data.frame` containing projected loss percentages (e.g., from
#'   `fastesm::esm_calc_src()`).
#' @param loss_col Column name containing positive percentage loss (`0..100`,
#'   default `"PercLoss"`).
#' @param baseline_col Optional column name containing baseline IUCN categories
#'   (`"LC"`, `"NT"`, `"VU"`, `"EN"`, `"CR"`) to compute combined highest-risk
#'   categories.
#' @param thresholds Named numeric thresholds (default
#'   `c(CR = 80, EN = 50, VU = 30, NT = 20)`).
#'
#' @return Input `src_df` augmented with `projected_category`,
#'   `zero_suitability_flag`, `projected_label`, and optional
#'   `combined_category`.
#' @references
#' IUCN Standards and Petitions Committee (2024). *Guidelines for Using the
#' IUCN Red List Categories and Criteria*, Version 16. Prepared by the Standards
#' and Petitions Committee.
#' <https://www.iucnredlist.org/documents/RedListGuidelines.pdf>.
#'
#' Thuiller, W., Lavorel, S., Araújo, M. B., Sykes, M. T. & Prentice, I. C.
#' (2005). Climate change threats to plant diversity in Europe. *Proceedings of
#' the National Academy of Sciences*, 102(23), 8245-8250.
#' <https://doi.org/10.1073/pnas.0409902102>.
#' @examples
#' df <- data.frame(species = c("SpA", "SpB"), PercLoss = c(85, 25))
#' biodiv_iucn_projected(df)
#' @export
biodiv_iucn_projected <- function(src_df,
                                  loss_col = "PercLoss",
                                  baseline_col = NULL,
                                  thresholds = c(CR = 80, EN = 50, VU = 30, NT = 20)) {
  if (!is.data.frame(src_df)) {
    stop("`src_df` must be a `data.frame`.", call. = FALSE)
  }
  if (!(loss_col %in% names(src_df))) {
    stop(sprintf("Column '%s' not found in `src_df`.", loss_col), call. = FALSE)
  }
  req_thr <- c("CR", "EN", "VU", "NT")
  if (!is.numeric(thresholds) || is.null(names(thresholds)) || !all(req_thr %in% names(thresholds))) {
    stop("`thresholds` must be a named numeric vector containing 'CR', 'EN', 'VU', and 'NT'.", call. = FALSE)
  }
  thr_v <- as.numeric(thresholds[req_thr])
  if (any(!is.finite(thr_v)) || any(thr_v <= 0) || any(thr_v > 100) ||
      !(thr_v[1L] > thr_v[2L] && thr_v[2L] > thr_v[3L] && thr_v[3L] > thr_v[4L])) {
    stop("`thresholds` must be finite values in (0, 100] strictly ordered CR > EN > VU > NT > 0.", call. = FALSE)
  }
  raw_loss <- src_df[[loss_col]]
  if (!is.numeric(raw_loss)) {
    stop(sprintf("Column '%s' in `src_df` must be numeric.", loss_col), call. = FALSE)
  }
  loss <- as.numeric(raw_loss)
  if (any(is.infinite(loss) | is.nan(loss))) {
    stop(sprintf("Column '%s' must not contain Inf, -Inf, or NaN (use NA for missing values).", loss_col), call. = FALSE)
  }
  fin_l <- !is.na(loss)
  if (any(loss[fin_l] < 0 | loss[fin_l] > 100)) {
    stop(sprintf("Column '%s' must contain percentage losses in [0, 100].", loss_col), call. = FALSE)
  }
  pcat <- ifelse(!is.finite(loss), NA_character_,
          ifelse(loss >= thresholds[["CR"]], "CR",
          ifelse(loss >= thresholds[["EN"]], "EN",
          ifelse(loss >= thresholds[["VU"]], "VU",
          ifelse(loss >= thresholds[["NT"]], "NT", "LC")))))

  zflag <- is.finite(loss) & (loss >= 100 - 1e-9)
  plbl  <- ifelse(zflag, "CR (100% loss)", pcat)

  out <- src_df
  out$projected_category    <- pcat
  out$zero_suitability_flag <- zflag
  out$projected_label       <- plbl

  if (!is.null(baseline_col) && baseline_col %in% names(src_df)) {
    rk <- c(LC = 0L, NT = 1L, VU = 2L, EN = 3L, CR = 4L)
    r_base <- unname(rk[as.character(src_df[[baseline_col]])])
    r_proj <- unname(rk[pcat])
    r_comb <- ifelse(is.na(r_base) & is.na(r_proj), NA_integer_,
              ifelse(is.na(r_base), r_proj,
              ifelse(is.na(r_proj), r_base, pmax(r_base, r_proj))))
    out$combined_category <- ifelse(is.na(r_comb), NA_character_, names(rk)[r_comb + 1L])
  }
  .fc_attach_meta(
    out,
    function_name = "biodiv_iucn_projected",
    multi_tree    = FALSE,
    n_trees       = 0L,
    n_threads     = 1L,
    seed          = NA_integer_,
    parity_ref    = "IUCN Red List Guidelines v16"
  )
}

#' Full-Phylogeny ED, Legacy EDGE1 (Isaac 2007), Modern EDGE2 (Gumbs et al. 2023), and Spatial Sum EDGE / \eqn{\Delta\text{EDGE}}
#'
#' Computes Evolutionary Distinctiveness and Global Endangerment on the **full**
#' regional/clade phylogeny (never silently pruning to the focal assemblage),
#' explicitly checking pruned-tree inflation (`ED_pruned_diag`/`ED2_pruned_diag`
#' and `ED_inflation_ratio`/`ED2_inflation_ratio`). Supports both:
#' \itemize{
#'   \item `method = "edge1"` (default for backward compatibility): exact
#'     Fair-Proportion `ED` and Isaac et al. (2007)
#'     \eqn{\text{EDGE} = \ln(1 + \text{ED}) + \text{GE} \ln(2)}.
#'   \item `method = "edge2"`: modern Gumbs et al. (2023) expected phylogenetic
#'     diversity loss (\eqn{\text{ED2}_i = L_{\text{term}}(i) + \sum_{e=(u\to v)\in\text{anc}(i),\, v\neq i} L_e \prod_{k\in\text{desc}(v)\setminus\{i\}} p_k}
#'     and \eqn{\text{EDGE2}_i = \text{ED2}_i \times p_i}) evaluated in exact
#'     \eqn{O(V+E)} division-free compiled C++17 across the complete phylogeny,
#'     either deterministically for fixed `pext_map` (or `n_pext_draws = 1L`) or
#'     propagating `GE2` extinction-probability uncertainty across `n_pext_draws`
#'     draws via `fastcons`'s local uniform-quintile monotone spline sampler
#'     (see Details).
#' }
#' Optionally maps strictly monotone spatial `Sum_EDGE`/`Sum_EDGE2` and
#' 0-centred `dEDGE`/`dEDGE2` across baseline and future bit-packed range cubes
#' in C++17 OpenMP with `1T == 8T` bit-identical determinism.
#'
#' @details
#' **Fixed-probability `ED2` identity vs. local `GE2` uncertainty sampler:**
#' For any supplied vector of tip extinction probabilities (`pext_map` or
#' `n_pext_draws = 1L` using the five published Gumbs et al. 2023 category
#' medians `LC = 0.060625`, `NT = 0.12125`, `VU = 0.2425`, `EN = 0.485`,
#' `CR = 0.97` from `0.97 / 2^k`, with `DD = NE = 0.2425` and `EW = EX = 1.0`),
#' `biodiv_edge(method = "edge2")` evaluates the exact `ED2` and `EDGE2`
#' equations. When `n_pext_draws > 1L` and `pext_map = NULL`, uncertainty draws
#' are generated by a local uniform-quintile monotone Fritsch-Carlson spline
#' (`stats::splinefun(..., method = "monoH.FC")` passing through knots
#' `x = c(0, 0.1, 0.3, 0.5, 0.7, 0.9, 1)` and
#' `y = c(0.0001, 0.060625, 0.12125, 0.2425, 0.485, 0.97, 0.9999)`). Assessed
#' categories draw uniformly within their quintile (`[0, 0.2]` through
#' `[0.8, 1.0]`), `DD` and `NE` draw uniformly across `[0, 1]`, `EW` and `EX`
#' are fixed at `1.0`, and unlisted background tree tips default to
#' `unlisted_pext`. This local spline sampler differs from the original
#' `GE.2.calc` reference script (which fits a quartic polynomial to 1,000,000
#' sampled ranks with clipping and stochastic thinning), so multi-draw credible
#' intervals (`ED2_q025`--`ED2_q975`, `EDGE2_q025`--`EDGE2_q975`) reflect the
#' local spline law while fixed-probability identities remain exact.
#'
#' @param full_tree Rooted `ape::phylo` regional/clade phylogeny (full tree).
#'   Tip labels and assessment species IDs must each be unique, non-missing and non-blank.
#' @param iucn_table `data.frame` with species names and IUCN categories
#'   (`LC`, `NT`, `VU`, `EN`, `CR`, `DD`, `NE`, `EW`, `EX`).
#' @param cube Optional baseline assemblage (`esm_cube`, `biodiv_slice`,
#'   `SpatRaster`, or matrix) for spatial `Sum_EDGE` / `Sum_EDGE2`.
#' @param fut_cube Optional future assemblage for spatial `dEDGE` / `dEDGE2`.
#'   Species order must match. Spatial inputs must share grid dimensions, extent,
#'   CRS and ordered valid cells. Two non-spatial matrices are paired by row position.
#' @param regime,cur_scenario,fut_scenario Optional `esm_cube` selectors.
#' @param species_col,cat_col Column names in `iucn_table` (defaults
#'   `"species"`, `"category"`).
#' @param ge_weights Named numeric Global Endangerment weights for
#'   `method = "edge1"` (default Isaac et al. 2007:
#'   `c(LC = 0, NT = 1, VU = 2, EN = 3, CR = 4)`).
#' @param audit_pruned Logical; if `TRUE` (default) and focal species are a
#'   strict subset of `full_tree`, reports pruned-tree ED/ED2 inflation
#'   diagnostics.
#' @param as_raster Logical; if `TRUE` and `cube` has `grid_meta`, exports
#'   spatial `Sum_EDGE`/`dEDGE` (or `Sum_EDGE2`/`dEDGE2`) as `SpatRaster`.
#' @param n_threads Integer OpenMP threads for spatial bitset summation
#'   (default `1L`).
#' @param method `"edge1"` (Isaac et al. 2007, default for backward
#'   compatibility) or `"edge2"` (Gumbs et al. 2023 expected evolutionary loss).
#' @param pext_map Optional named numeric vector of fixed 50-year extinction
#'   probabilities in `[0, 1]` used when `method = "edge2"`. Names may match
#'   IUCN category codes (e.g., `c(LC = 0.060625, NT = 0.12125, VU = 0.2425, EN = 0.485, CR = 0.97)`)
#'   or tip labels in `full_tree$tip.label`. When supplied (or when
#'   `n_pext_draws == 1L`), computes exact deterministic `ED2` and `EDGE2`.
#' @param n_pext_draws Positive integer number of local monotone-spline `GE2`
#'   extinction-probability uncertainty draws when `method = "edge2"` and
#'   `pext_map = NULL` (default `100L`; set `1L` for deterministic Gumbs et al.
#'   2023 category medians).
#' @param unlisted_pext Default 50-year extinction probability in `[0, 1]` for
#'   background tips present in `full_tree` but absent from `iucn_table` when
#'   `method = "edge2"` (default `0.060625`, the Gumbs et al. 2023 `LC` median).
#' @param seed Deterministic integer seed for `method = "edge2"` uncertainty
#'   draws (default `123L`; preserves `.Random.seed`).
#'
#' @return An object of class `"biodiv_edge"` containing `$species_table` (with
#'   `ED_full`, `GE`, `EDGE` for `"edge1"`, or full-tree `ED2`, `ED2_q025`,
#'   `ED2_q975`, `GE2`, `EDGE2`, `EDGE2_q025`, `EDGE2_q975` for `"edge2"`),
#'   optional `$spatial` (`data.frame` with `Sum_EDGE_cur`/`Sum_EDGE_fut`/`dEDGE`
#'   for `"edge1"` or `Sum_EDGE2_cur`/`Sum_EDGE2_fut`/`dEDGE2` for `"edge2"`),
#'   optional `$raster`, and `$metadata`.
#' @references
#' Gumbs, R., Gray, C. L., Böhm, M., Burfield, I. J., Couchman, O. R.,
#' Faith, D. P., Forest, F., Hoffmann, M., Isaac, N. J. B., Jetz, W.,
#' Mace, G. M., Mooers, A. O., Safi, K., Scott, O., Steel, M., Tucker, C. M.,
#' Pearse, W. D., Owen, N. R. & Rosindell, J. (2023). The EDGE2 protocol:
#' Advancing the prioritisation of Evolutionarily Distinct and Globally
#' Endangered species for practical conservation action. *PLOS Biology*,
#' 21(2), e3001991. <https://doi.org/10.1371/journal.pbio.3001991>.
#'
#' Isaac, N. J. B., Turvey, S. T., Collen, B., Waterman, C. & Baillie, J. E. M.
#' (2007). Mammals on the EDGE: conservation priorities based on threat and
#' phylogeny. *PLoS ONE*, 2(3), e296.
#' <https://doi.org/10.1371/journal.pone.0000296>.
#'
#' Redding, D. W. & Mooers, A. Ø. (2006). Incorporating evolutionary measures
#' into conservation prioritization. *Conservation Biology*, 20(6), 1670-1678.
#' <https://doi.org/10.1111/j.1523-1739.2006.00555.x>.
#' @examples
#' set.seed(1)
#' tr <- ape::rtree(6L, tip.label = paste0("sp", 1:6))
#' tbl <- data.frame(
#'   species = paste0("sp", 1:4),
#'   category = c("CR", "EN", "VU", "LC"),
#'   stringsAsFactors = FALSE
#' )
#' res <- biodiv_edge(tr, tbl, method = "edge2", n_pext_draws = 1L)
#' res$species_table[, c("species", "ED2", "EDGE2")]
#' @export
biodiv_edge <- function(full_tree,
                        iucn_table,
                        cube = NULL,
                        fut_cube = NULL,
                        regime = NULL,
                        cur_scenario = NULL,
                        fut_scenario = NULL,
                        species_col = "species",
                        cat_col = "category",
                        ge_weights = c(LC = 0, NT = 1, VU = 2, EN = 3, CR = 4),
                        audit_pruned = TRUE,
                        as_raster = FALSE,
                        n_threads = 1L,
                        method = c("edge1", "edge2"),
                        pext_map = NULL,
                        n_pext_draws = 100L,
                        unlisted_pext = 0.060625,
                        seed = 123L) {
  method <- match.arg(method)
  if (!inherits(full_tree, "phylo") || !ape::is.rooted(full_tree)) {
    stop("`full_tree` must be a rooted 'phylo' object.", call. = FALSE)
  }
  if (!is.data.frame(iucn_table) || !all(c(species_col, cat_col) %in% names(iucn_table))) {
    stop(sprintf("`iucn_table` must be a data.frame containing columns '%s' and '%s'.", species_col, cat_col), call. = FALSE)
  }
  nt <- .fc_resolve_threads(n_threads)

  # Validate the join keys before either pruning or mapping categories to tips.
  sp_focal <- as.character(iucn_table[[species_col]])
  .fc_check_keys(full_tree$tip.label, "full_tree tip labels")
  .fc_check_keys(sp_focal, "iucn_table species IDs", nrow(iucn_table))
  cat_raw   <- trimws(as.character(iucn_table[[cat_col]]))
  cat_raw[!is.na(cat_raw) & !nzchar(cat_raw)] <- NA_character_
  cat_focal <- toupper(cat_raw)
  matched_tips <- intersect(sp_focal, full_tree$tip.label)

  if (method == "edge2") {
    if (!is.numeric(unlisted_pext) || length(unlisted_pext) != 1L ||
        !is.finite(unlisted_pext) || unlisted_pext < 0 || unlisted_pext > 1) {
      stop("`unlisted_pext` must be a single finite probability in [0, 1].", call. = FALSE)
    }
    if (!is.numeric(n_pext_draws) || length(n_pext_draws) != 1L ||
        !is.finite(n_pext_draws) || n_pext_draws < 1 || n_pext_draws != floor(n_pext_draws)) {
      stop("`n_pext_draws` must be a single positive integer.", call. = FALSE)
    }
    n_draws <- as.integer(n_pext_draws)
    tips_all <- full_tree$tip.label
    n_tips_all <- length(tips_all)

    # Validate explicit pext_map early and reject unrecognized non-NA IUCN categories
    valid_iucn <- c("LC", "NT", "VU", "EN", "CR", "DD", "NE", "EW", "EX")
    pm_use <- NULL
    is_species_map <- FALSE
    if (!is.null(pext_map)) {
      if (!is.numeric(pext_map) || is.null(names(pext_map)) || length(pext_map) == 0L ||
          any(!is.finite(pext_map)) || any(pext_map < 0 | pext_map > 1)) {
        stop("`pext_map` must be a non-empty named numeric vector of finite probabilities in [0, 1].", call. = FALSE)
      }
      .fc_check_keys(names(pext_map), "pext_map names")
      pm_use <- pext_map
      pm_upper <- toupper(trimws(names(pm_use)))
      matched_tips_pm <- names(pm_use) %in% tips_all
      matched_cats_pm <- (pm_upper %in% valid_iucn) | (pm_upper %in% cat_focal[!is.na(cat_focal)])
      is_species_map <- any(matched_tips_pm)
      if (is_species_map) {
        unmatched_sp <- names(pm_use)[!matched_tips_pm]
        if (length(unmatched_sp) > 0L) {
          warning(sprintf(
            "`pext_map` contains %d species name(s) absent from `full_tree$tip.label`: %s.",
            length(unmatched_sp), paste(utils::head(unmatched_sp, 10L), collapse = ", ")
          ), call. = FALSE)
        }
      } else {
        if (!any(matched_cats_pm)) {
          stop(sprintf(
            "None of the names in `pext_map` match `full_tree$tip.label`, standard IUCN categories, or `iucn_table[[%s]]`: %s.",
            cat_col, paste(utils::head(names(pm_use), 10L), collapse = ", ")
          ), call. = FALSE)
        }
        .fc_check_keys(pm_upper, "pext_map category names")
        names(pm_use) <- pm_upper
      }
    }
    valid_cats <- if (!is.null(pm_use) && !is_species_map) union(valid_iucn, names(pm_use)) else valid_iucn
    bad_cats <- unique(cat_focal[!is.na(cat_focal) & !(cat_focal %in% valid_cats)])
    if (length(bad_cats) > 0L) {
      stop(sprintf("Unrecognized IUCN Red List category(ies) in `%s`: %s.", cat_col, paste(bad_cats, collapse = ", ")),
           call. = FALSE)
    }

    # Map focal categories onto the full phylogeny (unlisted background tips default to unlisted_pext / LC)
    full_cats <- rep(NA_character_, n_tips_all)
    names(full_cats) <- tips_all
    idx_m <- match(sp_focal, tips_all)
    ok_m <- !is.na(idx_m)
    full_cats[idx_m[ok_m]] <- cat_focal[ok_m]

    deterministic_mode <- !is.null(pext_map) || n_draws == 1L
    if (deterministic_mode) {
      pm <- if (is.null(pm_use)) .fc_ge2_medians() else pm_use
      p_all <- rep(as.numeric(unlisted_pext), n_tips_all)
      names(p_all) <- tips_all
      if (is_species_map) {
        hit_sp <- intersect(names(pm), tips_all)
        p_all[hit_sp] <- as.numeric(pm[hit_sp])
        focal_na_ge2 <- !(sp_focal %in% names(pm))
      } else {
        hit_cat <- !is.na(full_cats) & (full_cats %in% names(pm))
        p_all[hit_cat] <- as.numeric(pm[full_cats[hit_cat]])
        focal_na_ge2 <- is.na(cat_focal) | !(cat_focal %in% names(pm))
      }
      if (!is.null(pm_use) && length(sp_focal) > 0L && all(focal_na_ge2)) {
        warning("None of the focal species in `iucn_table` matched `pext_map`; returning NA for GE2 and EDGE2.", call. = FALSE)
      }
      ed2_all <- .fc_edge2_ed2(full_tree, p_all)
      edge2_all <- ed2_all * p_all

      ed2_med <- unname(ed2_all[sp_focal])
      ed2_lo  <- ed2_med
      ed2_hi  <- ed2_med
      ge2_med <- unname(p_all[sp_focal])
      e2_med  <- unname(edge2_all[sp_focal])
      e2_lo   <- e2_med
      e2_hi   <- e2_med
      n_draws_eff <- 1L
    } else {
      # Multi-draw Gumbs et al. (2023) GE2 uncertainty propagation across the full tree
      p_mat <- .fc_draw_ge2_matrix(full_cats, n_draws = n_draws, seed = as.integer(seed),
                                   unlisted_pext = unlisted_pext)
      rownames(p_mat) <- tips_all
      p0 <- as.integer(full_tree$edge[, 1L] - 1L)
      c0 <- as.integer(full_tree$edge[, 2L] - 1L)
      el <- as.numeric(full_tree$edge.length)
      nn <- as.integer(full_tree$Nnode)

      ed2_draws <- matrix(NA_real_, nrow = n_tips_all, ncol = n_draws)
      e2_draws  <- matrix(NA_real_, nrow = n_tips_all, ncol = n_draws)
      for (d in seq_len(n_draws)) {
        ed2_d <- edge2_ed2_cpp(p0, c0, el, p_mat[, d], as.integer(n_tips_all), nn)
        ed2_draws[, d] <- ed2_d
        e2_draws[, d]  <- ed2_d * p_mat[, d]
      }
      rownames(ed2_draws) <- tips_all
      rownames(e2_draws)  <- tips_all

      q_row <- function(mat, idx_sp, probs) {
        out_m <- matrix(NA_real_, nrow = length(idx_sp), ncol = length(probs))
        for (i in seq_along(idx_sp)) {
          ri <- idx_sp[i]
          if (!is.na(ri)) {
            out_m[i, ] <- as.numeric(stats::quantile(mat[ri, ], probs = probs, names = FALSE))
          }
        }
        out_m
      }
      ed2_q <- q_row(ed2_draws, idx_m, c(0.025, 0.5, 0.975))
      e2_q  <- q_row(e2_draws,  idx_m, c(0.025, 0.5, 0.975))
      ge2_q <- q_row(p_mat,     idx_m, 0.5)

      ed2_lo  <- ed2_q[, 1L]; ed2_med <- ed2_q[, 2L]; ed2_hi <- ed2_q[, 3L]
      e2_lo   <- e2_q[, 1L];  e2_med  <- e2_q[, 2L];  e2_hi  <- e2_q[, 3L]
      ge2_med <- ge2_q[, 1L]
      focal_na_ge2 <- is.na(cat_focal)
      n_draws_eff <- n_draws
      p_all <- apply(p_mat, 1L, stats::median)
      names(p_all) <- tips_all
    }
    if (any(focal_na_ge2)) {
      ge2_med[focal_na_ge2] <- NA_real_
      e2_med[focal_na_ge2]  <- NA_real_
      e2_lo[focal_na_ge2]   <- NA_real_
      e2_hi[focal_na_ge2]   <- NA_real_
    }

    ed2_pruned <- rep(NA_real_, length(sp_focal))
    ed2_ratio  <- rep(NA_real_, length(sp_focal))
    if (isTRUE(audit_pruned) && length(matched_tips) >= 3L && length(matched_tips) < length(full_tree$tip.label)) {
      phy_pr <- ape::keep.tip(full_tree, matched_tips)
      if (deterministic_mode) {
        ed2_pr_all <- .fc_edge2_ed2(phy_pr, p_all[phy_pr$tip.label])
        ed2_pruned <- unname(ed2_pr_all[sp_focal])
      } else {
        # Compute pruned ED2 per draw before taking the median so ED2_inflation_ratio is unbiased
        p0_pr <- as.integer(phy_pr$edge[, 1L] - 1L)
        c0_pr <- as.integer(phy_pr$edge[, 2L] - 1L)
        el_pr <- as.numeric(phy_pr$edge.length)
        nn_pr <- as.integer(phy_pr$Nnode)
        n_pr  <- length(phy_pr$tip.label)
        pr_idx <- match(phy_pr$tip.label, tips_all)
        ed2_pr_draws <- matrix(NA_real_, nrow = n_pr, ncol = n_draws)
        for (d in seq_len(n_draws)) {
          ed2_pr_draws[, d] <- edge2_ed2_cpp(p0_pr, c0_pr, el_pr, p_mat[pr_idx, d], as.integer(n_pr), nn_pr)
        }
        ed2_pruned <- q_row(ed2_pr_draws, match(sp_focal, phy_pr$tip.label), 0.5)[, 1L]
      }
      ed2_ratio  <- ifelse(is.finite(ed2_med) & ed2_med > 0, ed2_pruned / ed2_med, NA_real_)
    }

    sp_df <- data.frame(
      species             = sp_focal,
      category            = cat_focal,
      ED2                 = ed2_med,
      ED2_q025            = ed2_lo,
      ED2_q975            = ed2_hi,
      ED2_pruned_diag     = ed2_pruned,
      ED2_inflation_ratio = ed2_ratio,
      GE2                 = ge2_med,
      EDGE2               = e2_med,
      EDGE2_q025          = e2_lo,
      EDGE2_q975          = e2_hi,
      stringsAsFactors    = FALSE
    )

    spatial_df <- NULL
    r_out <- NULL
    if (!is.null(cube)) {
      sl0 <- fastbiodiv::biodiv_as_cube(cube, regime = regime, scenario = cur_scenario)
      .fc_check_keys(sl0$species, "cube species IDs", sl0$n_species)
      e_vec <- sp_df$EDGE2[match(sl0$species, sp_df$species)]
      e_vec[is.na(e_vec)] <- NA_real_
      s_cur <- sum_edge_bitset_cpp(sl0$bits_raw, as.numeric(sl0$n_valid_cells), sl0$n_species,
                                   as.numeric(e_vec), n_threads = nt)
      spatial_df <- data.frame(Sum_EDGE2_cur = s_cur)

      if (!is.null(fut_cube)) {
        sl1 <- fastbiodiv::biodiv_as_cube(fut_cube, regime = regime, scenario = fut_scenario)
        .fc_check_edge_support(sl0, sl1)
        s_fut <- sum_edge_bitset_cpp(sl1$bits_raw, as.numeric(sl1$n_valid_cells), sl1$n_species,
                                     as.numeric(e_vec), n_threads = nt)
        spatial_df$Sum_EDGE2_fut <- s_fut
        spatial_df$dEDGE2        <- s_fut - s_cur
      }

      if (isTRUE(as_raster) && !is.null(sl0$grid_meta)) {
        r_out <- fastbiodiv::biodiv_to_raster(spatial_df, sl0)
      }
    }

    res_obj <- structure(
      list(
        species_table = sp_df,
        spatial       = spatial_df,
        raster        = r_out,
        metadata      = list(
          method              = "edge2",
          n_full_tree_tips    = length(full_tree$tip.label),
          n_focal_species     = length(sp_focal),
          n_scored_edge       = sum(is.finite(e2_med)),
          n_pext_draws        = as.integer(n_draws_eff),
          deterministic_pext  = deterministic_mode,
          seed                = as.integer(seed),
          median_ed_inflation = if (any(is.finite(ed2_ratio))) stats::median(ed2_ratio, na.rm = TRUE) else NA_real_
        )
      ),
      class = "biodiv_edge"
    )
    return(.fc_attach_meta(
      res_obj,
      function_name = "biodiv_edge",
      multi_tree    = FALSE,
      n_trees       = 1L,
      n_threads     = nt,
      seed          = as.integer(seed),
      parity_ref    = if (deterministic_mode) "Gumbs et al. (2023) EDGE2 (exact fixed-p_ext)" else "Gumbs et al. (2023) EDGE2 (fixed-p_ext parity; local Fritsch-Carlson spline for category GE2 draws)",
      extra         = list(method = "edge2", n_pext_draws = as.integer(n_draws_eff))
    ))
  }

  ed_full_all <- .fc_fair_proportion_ed(full_tree)
  ed_full <- unname(ed_full_all[sp_focal])
  ge_val  <- unname(ge_weights[cat_focal])
  edge_sc <- ifelse(is.finite(ed_full) & is.finite(ge_val),
                    log(1 + ed_full) + ge_val * log(2),
                    NA_real_)

  ed_pruned <- rep(NA_real_, length(sp_focal))
  ed_ratio  <- rep(NA_real_, length(sp_focal))
  if (isTRUE(audit_pruned) && length(matched_tips) >= 3L && length(matched_tips) < length(full_tree$tip.label)) {
    phy_pr <- ape::keep.tip(full_tree, matched_tips)
    ed_pr_all <- .fc_fair_proportion_ed(phy_pr)
    ed_pruned <- unname(ed_pr_all[sp_focal])
    ed_ratio  <- ifelse(is.finite(ed_full) & ed_full > 0, ed_pruned / ed_full, NA_real_)
  }

  sp_df <- data.frame(
    species            = sp_focal,
    category           = cat_focal,
    ED_full            = ed_full,
    ED_pruned_diag     = ed_pruned,
    ED_inflation_ratio = ed_ratio,
    GE                 = as.numeric(ge_val),
    EDGE               = edge_sc,
    stringsAsFactors   = FALSE
  )

  spatial_df <- NULL
  r_out <- NULL
  if (!is.null(cube)) {
    sl0 <- fastbiodiv::biodiv_as_cube(cube, regime = regime, scenario = cur_scenario)
    .fc_check_keys(sl0$species, "cube species IDs", sl0$n_species)
    e_vec <- sp_df$EDGE[match(sl0$species, sp_df$species)]
    e_vec[is.na(e_vec)] <- NA_real_
    s_cur <- sum_edge_bitset_cpp(sl0$bits_raw, as.numeric(sl0$n_valid_cells), sl0$n_species,
                                 as.numeric(e_vec), n_threads = nt)
    spatial_df <- data.frame(Sum_EDGE_cur = s_cur)

    if (!is.null(fut_cube)) {
      sl1 <- fastbiodiv::biodiv_as_cube(fut_cube, regime = regime, scenario = fut_scenario)
      .fc_check_edge_support(sl0, sl1)
      s_fut <- sum_edge_bitset_cpp(sl1$bits_raw, as.numeric(sl1$n_valid_cells), sl1$n_species,
                                   as.numeric(e_vec), n_threads = nt)
      spatial_df$Sum_EDGE_fut <- s_fut
      spatial_df$dEDGE        <- s_fut - s_cur
    }

    if (isTRUE(as_raster) && !is.null(sl0$grid_meta)) {
      r_out <- fastbiodiv::biodiv_to_raster(spatial_df, sl0)
    }
  }

  res_obj <- structure(
    list(
      species_table = sp_df,
      spatial       = spatial_df,
      raster        = r_out,
      metadata      = list(
        method              = "edge1",
        n_full_tree_tips    = length(full_tree$tip.label),
        n_focal_species     = length(sp_focal),
        n_scored_edge       = sum(is.finite(edge_sc)),
        median_ed_inflation = if (any(is.finite(ed_ratio))) stats::median(ed_ratio, na.rm = TRUE) else NA_real_
      )
    ),
    class = "biodiv_edge"
  )
  .fc_attach_meta(
    res_obj,
    function_name = "biodiv_edge",
    multi_tree    = FALSE,
    n_trees       = 1L,
    n_threads     = nt,
    seed          = NA_integer_,
    parity_ref    = "Isaac et al. (2007) EDGE1",
    extra         = list(method = "edge1")
  )
}

#' @export
print.biodiv_edge <- function(x, ...) {
  m_lbl <- if (!is.null(x$metadata$method)) toupper(x$metadata$method) else "EDGE1"
  cat(sprintf("<biodiv_edge [%s]> %d focal species (%d scored on %d-tip full tree)\n",
              m_lbl, x$metadata$n_focal_species, x$metadata$n_scored_edge, x$metadata$n_full_tree_tips))
  if (is.finite(x$metadata$median_ed_inflation)) {
    cat(sprintf("  Pruned-tree ED inflation audit: median %.2fx\n", x$metadata$median_ed_inflation))
  }
  invisible(x)
}

#' @export
summary.biodiv_edge <- function(object, ...) {
  object$species_table
}
