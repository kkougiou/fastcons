#' C++17 OpenMP Complementarity Conservation Prioritization (CAZ / ABF) & 30x30 Curves
#'
#' Computes continuous `[0, 1]` conservation priority rankings directly on
#' `cell_major_u64` bitsets using Moilanen's Zonation reverse-greedy removal
#' rules; Core-Area Zonation (`"caz"`, maximizing protection of every species'
#' rarest remaining fraction) or Additive Benefit Function (`"abf"`, smooth
#' power-law richness + rarity complementarity); with optional species weights
#' (e.g., `EDGE`, IUCN threat, endemism), per-cell acquisition cost, and
#' locked-in existing protected areas for `30x30` network expansion.
#'
#' @param x An `"esm_cube"`, cube directory, `"biodiv_slice"`, `SpatRaster`, or
#'   binary matrix.
#' @param rule Marginal-loss removal rule: `"caz"` (default; Core-Area Zonation)
#'   or `"abf"` (Additive Benefit Function).
#' @param tree Optional rooted `ape::phylo` phylogeny covering all species in
#'   `x`. When supplied, runs `CAZ`/`ABF` complementarity prioritization
#'   directly on bit-packed phylogenetic **branches** weighted by exact branch
#'   lengths \eqn{L_e} (maximizing conserved evolutionary history) and attaches
#'   `$phylo_curves` and `$phylo_targets` (`10%`, `30%`, `50%` Faith PD and
#'   branch-length-weighted range representation).
#' @param sp_weights Optional named or species-aligned numeric vector of
#'   positive species conservation weights (defaults to equal weights `1.0`).
#' @param cell_cost Optional numeric vector (length `n_valid_cells`) or
#'   single-layer `SpatRaster` of positive per-cell conservation costs (defaults
#'   to uniform cost `1.0`).
#' @param locked_in Optional existing protected-area mask to lock into the top
#'   priority tier: logical vector (length `n_valid_cells`), single-layer
#'   `SpatRaster` (`> 0`), or `sf`/`SpatVector` polygons!
#' @param abf_z Power-law exponent `z` for `rule = "abf"` (default `0.25`).
#' @param warp_factor Number of lowest-priority cells removed per iteration
#'   (`1L` = exact cell-by-cell removal; `NULL` auto-sets `1L` for
#'   `<= 3000` valid cells and `round(n_valid_cells / 500)` above that size).
#' @param regime,scenario Optional `esm_cube` selectors.
#' @param as_raster Logical; if `TRUE`, returns a continuous `[0, 1]` priority
#'   `SpatRaster` in `$raster`.
#' @param export_prioritizr Logical; if `TRUE` and `grid_meta` is available,
#'   attaches `$prioritizr_inputs`, a named list of aligned components (`cost`
#'   raster, `features` stack, optional `locked_in` raster, `weights`, and
#'   `units` metadata). Map fields explicitly when building a `prioritizr`
#'   problem: `p <- prioritizr::problem(x = inp$cost, features = inp$features)`,
#'   then apply `prioritizr::add_locked_in_constraints(p, inp$locked_in)` and
#'   `prioritizr::add_feature_weights(p, inp$weights)` as needed (do not pass
#'   the `$prioritizr_inputs` list wholesale to `prioritizr::problem()`).
#'   Exporting inputs does not solve a MILP.
#' @param export_only Logical; if `TRUE` (requires `export_prioritizr = TRUE`
#'   and spatial `grid_meta`), validates `cell_cost`/`locked_in` raster geometry
#'   and returns `$prioritizr_inputs` directly without running internal CAZ/ABF
#'   ranking (default `FALSE`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @details
#' **CAZ perturbed removal objective (`rule = "caz"`):** At each removal step,
#' cell \eqn{i}'s marginal-loss score is evaluated as
#' \eqn{(\max_j (w_j p_{ij}) + 10^{-9} \sum_j w_j p_{ij}) / c_i}, where
#' \eqn{p_{ij}} is cell \eqn{i}'s share of feature \eqn{j}'s remaining range
#' and \eqn{c_i} is cell cost. The `1e-9` additive sum term breaks exact ties
#' toward cells holding higher aggregate weighted representation, and can
#' reorder near-equal maxima differing by less than `1e-9` times their summed
#' representation difference (a perturbed objective, distinct from a strict
#' lexicographic tie rule and from `phylospatial::ps_prioritize()`'s forward
#' selection). When `tree` is supplied, `biodiv_prioritize()` runs reverse-greedy
#' removal directly on bit-packed phylogenetic branches weighted by branch
#' length, whereas `$prioritizr_inputs$features` always exports species layers.
#'
#' @return An object of class `"biodiv_priority"` with `$priority_rank` (`0..1`,
#'   `1` = highest conservation priority; `NULL` when `export_only = TRUE`),
#'   `$removal_order`, `$curves`, `$targets`, optional `$phylo_curves` and
#'   `$phylo_targets` (when `tree` is supplied), optional `$raster`, optional
#'   `$prioritizr_inputs`, and `$metadata`.
#'   `metadata$n_valid_cells` gives the default batch-size denominator.
#'   `metadata$n_occupied_cells` gives the representation-curve denominator
#'   for `pct_protected`, a percentage of occupied cells by count.
#' @references
#' Moilanen, A., Franco, A. M. A., Early, R. I., Fox, R., Wintle, B. & Thomas,
#' C. D. (2005). Prioritizing multiple-use landscapes for conservation: methods
#' for large multi-species planning problems. *Proceedings of the Royal Society
#' B: Biological Sciences*, 272(1575), 1885-1891.
#' <https://doi.org/10.1098/rspb.2005.3164>. (Zonation / Core-Area Zonation,
#' `CAZ`, framework.)
#'
#' Moilanen, A. (2007). Landscape Zonation, benefit functions and target-based
#' planning: Unifying reserve selection strategies. *Biological Conservation*,
#' 134(4), 571-579. <https://doi.org/10.1016/j.biocon.2006.09.008>. (Additive
#' Benefit Function, `ABF`.)
#'
#' Hanson, J. O., Schuster, R., Strimas-Mackey, M., Morrell, N., Edwards,
#' B. P. M., Arcese, P., Bennett, J. R. & Possingham, H. P. (2025). Systematic
#' conservation prioritization with the prioritizr R package. *Conservation
#' Biology*, 39(1), e14376. <https://doi.org/10.1111/cobi.14376>. (Target MILP
#' ecosystem for `export_prioritizr = TRUE`.)
#'
#' Kling, M. M. (2025). phylospatial: An R package for spatial phylogenetic
#' analysis with quantitative community data. *Methods in Ecology and
#' Evolution*, 16(6), 1075-1083. <https://doi.org/10.1111/2041-210X.70056>.
#' (Conceptual reference for phylogenetic branch-feature conservation
#' prioritization when `tree` is supplied.)
#' @examples
#' m <- matrix(c(1, 1, 0, 0,
#'               1, 0, 1, 0,
#'               0, 1, 1, 1), nrow = 4, ncol = 3,
#'             dimnames = list(NULL, c("sp1", "sp2", "sp3")))
#' pr <- biodiv_prioritize(m, rule = "caz", warp_factor = 1L)
#' pr$targets
#' @export
biodiv_prioritize <- function(x,
                              rule = c("caz", "abf"),
                              tree = NULL,
                              sp_weights = NULL,
                              cell_cost = NULL,
                              locked_in = NULL,
                              abf_z = 0.25,
                              warp_factor = NULL,
                              regime = NULL,
                              scenario = NULL,
                              as_raster = FALSE,
                              export_prioritizr = FALSE,
                              export_only = FALSE,
                              n_threads = 1L) {
  rule <- match.arg(rule)
  if (isTRUE(export_only) && !isTRUE(export_prioritizr)) {
    stop("`export_only = TRUE` requires `export_prioritizr = TRUE`.", call. = FALSE)
  }
  sl <- fastbiodiv::biodiv_as_cube(x, regime = regime, scenario = scenario)
  if (isTRUE(export_prioritizr) && is.null(sl$grid_meta)) {
    stop("`export_prioritizr = TRUE` requires spatial `grid_meta` (supply a `SpatRaster` or `esm_cube`).", call. = FALSE)
  }
  tmpl_meta <- if (!is.null(sl$grid_meta)) .fc_template_from_meta(sl$grid_meta) else NULL

  # Resolve species weights
  if (is.null(sp_weights)) {
    sw <- rep(1.0, sl$n_species)
  } else if (!is.null(names(sp_weights))) {
    idx <- match(sl$species, names(sp_weights))
    if (any(is.na(idx))) stop("`sp_weights` missing entries for some species in `x`.", call. = FALSE)
    sw <- as.numeric(sp_weights[idx])
  } else {
    if (length(sp_weights) != sl$n_species) stop("Unnamed `sp_weights` must have length `n_species`.", call. = FALSE)
    sw <- as.numeric(sp_weights)
  }
  if (any(!is.finite(sw) | sw <= 0)) {
    stop("`sp_weights` must contain only finite strictly positive values (> 0).", call. = FALSE)
  }

  # Resolve per-cell cost (with explicit raster geometry check)
  if (is.null(cell_cost)) {
    cc <- rep(1.0, sl$n_valid_cells)
  } else if (inherits(cell_cost, "SpatRaster")) {
    if (is.null(sl$grid_meta$valid_cells)) stop("`x` lacks `grid_meta$valid_cells` to index `cell_cost` raster.", call. = FALSE)
    if (!is.null(tmpl_meta) && !terra::compareGeom(tmpl_meta, cell_cost[[1L]], stopOnError = FALSE)) {
      stop("`cell_cost` raster geometry (dimensions, extent, or CRS) does not match `x`.", call. = FALSE)
    }
    cc <- as.numeric(terra::values(cell_cost[[1L]], mat = FALSE)[sl$grid_meta$valid_cells])
  } else {
    cc <- as.numeric(cell_cost)
    if (length(cc) != sl$n_valid_cells) stop("`cell_cost` length must equal `n_valid_cells`.", call. = FALSE)
  }
  if (any(!is.finite(cc) | cc <= 0)) {
    stop("`cell_cost` must contain only finite strictly positive values (> 0) on all valid cells.", call. = FALSE)
  }

  # Resolve optional locked-in existing protected areas (with explicit raster geometry check)
  lk <- logical(0)
  if (!is.null(locked_in)) {
    if (inherits(locked_in, "sf") || inherits(locked_in, "sfc") || inherits(locked_in, "SpatVector")) {
      if (is.null(sl$grid_meta)) stop("`x` lacks `grid_meta` to rasterize `locked_in` polygons.", call. = FALSE)
      v_pa <- if (inherits(locked_in, "sf") || inherits(locked_in, "sfc")) terra::vect(locked_in) else locked_in
      grid_crs <- if (is.character(sl$grid_meta$crs) && length(sl$grid_meta$crs) == 1L && !is.na(sl$grid_meta$crs)) sl$grid_meta$crs else ""
      pa_crs   <- terra::crs(v_pa)
      pa_crs   <- if (is.character(pa_crs) && length(pa_crs) == 1L && !is.na(pa_crs)) pa_crs else ""
      if (nzchar(grid_crs) && !nzchar(pa_crs)) {
        stop("`locked_in` vector layer has no CRS while `x` has a defined CRS; assign a CRS to `locked_in` before calling `biodiv_prioritize()`.",
             call. = FALSE)
      }
      if (nzchar(grid_crs) && nzchar(pa_crs) && !isTRUE(terra::same.crs(pa_crs, grid_crs))) {
        v_pa <- terra::project(v_pa, grid_crs)
      }
      r_lk <- terra::rasterize(v_pa, tmpl_meta, field = 1, background = 0)
      lv <- terra::values(r_lk, mat = FALSE)[sl$grid_meta$valid_cells]
      lk <- !is.na(lv) & (lv > 0)
    } else if (inherits(locked_in, "SpatRaster")) {
      if (is.null(sl$grid_meta$valid_cells)) stop("`x` lacks `grid_meta$valid_cells`.", call. = FALSE)
      if (!is.null(tmpl_meta) && !terra::compareGeom(tmpl_meta, locked_in[[1L]], stopOnError = FALSE)) {
        stop("`locked_in` raster geometry (dimensions, extent, or CRS) does not match `x`.", call. = FALSE)
      }
      lv <- terra::values(locked_in[[1L]], mat = FALSE)[sl$grid_meta$valid_cells]
      lk <- !is.na(lv) & (lv > 0)
    } else {
      lk <- as.logical(locked_in)
      if (length(lk) != sl$n_valid_cells) stop("`locked_in` length must equal `n_valid_cells`.", call. = FALSE)
      lk[is.na(lk)] <- FALSE
    }
  }

  build_prioritizr_bundle <- function() {
    m_sp <- fastbiodiv::biodiv_unpack(sl)
    area_vec <- sl$grid_meta$cell_area_vec_km2
    if (is.null(area_vec)) area_vec <- sl$cell_area_km2
    area_summary <- if (!is.null(area_vec) && length(area_vec) > 0L && any(is.finite(area_vec))) {
      c(
        min    = min(area_vec, na.rm = TRUE),
        median = stats::median(area_vec, na.rm = TRUE),
        max    = max(area_vec, na.rm = TRUE)
      )
    } else {
      NULL
    }
    list(
      cost      = fastbiodiv::biodiv_to_raster(cc, sl, layer_names = "cost"),
      features  = fastbiodiv::biodiv_to_raster(m_sp, sl, layer_names = sl$species),
      locked_in = if (length(lk) == sl$n_valid_cells) fastbiodiv::biodiv_to_raster(as.integer(lk), sl, layer_names = "locked_in") else NULL,
      weights   = stats::setNames(sw, sl$species),
      units     = list(
        cost_units            = if (is.null(cell_cost)) "uniform_unit_per_cell" else "user_supplied_cost_per_cell",
        feature_units         = "binary_presence_absence_0_1",
        target_unit_note      = "Features are binary 0/1 presence per planning unit (cell). In prioritizr, add_relative_targets(p) targets fraction p of occupied cells per species and add_absolute_targets(k) targets k occupied cells; weight features by cell area in km^2 if targeting physical area directly.",
        crs                   = if (!is.null(sl$grid_meta$crs)) sl$grid_meta$crs else "",
        area_mode             = if (!is.null(sl$grid_meta$area_mode)) sl$grid_meta$area_mode else NA_character_,
        cell_area_km2_summary = area_summary
      )
    )
  }

  if (isTRUE(export_only)) {
    pz_in <- build_prioritizr_bundle()
    out_ex <- structure(
      list(
        priority_rank     = NULL,
        removal_order     = NULL,
        curves            = NULL,
        targets           = NULL,
        phylo_curves      = NULL,
        phylo_targets     = NULL,
        raster            = NULL,
        prioritizr_inputs = pz_in,
        metadata          = list(
          rule = rule, phylogenetic = !is.null(tree), n_edges = 0L,
          abf_z = abf_z, warp_factor = NA_integer_,
          export_only = TRUE,
          export_prioritizr = TRUE,
          n_locked_in = if (length(lk) > 0L) sum(lk) else 0L,
          n_cells = sl$n_valid_cells, n_valid_cells = sl$n_valid_cells,
          n_occupied_cells = NA_integer_, n_species = sl$n_species
        )
      ),
      class = "biodiv_priority"
    )
    return(.fc_attach_meta(
      out_ex,
      function_name = "biodiv_prioritize",
      n_threads = 1L,
      extra = list(
        rule = rule,
        phylogenetic = !is.null(tree),
        export_prioritizr = TRUE,
        export_only = TRUE
      )
    ))
  }

  # Choose the default batch size from the valid landscape cells.
  if (is.null(warp_factor)) {
    wf <- if (sl$n_valid_cells <= 3000L) 1L else max(1L, as.integer(round(sl$n_valid_cells / 500L)))
  } else {
    wf <- max(1L, as.integer(warp_factor))
  }

  nt <- .fc_resolve_threads(n_threads)
  has_tree <- !is.null(tree)
  phylo_curves <- NULL
  phylo_targets <- NULL
  n_edges_used <- 0L

  if (has_tree) {
    tb <- .fc_prepare_tree_bits(tree, sl$species)
    n_edges_used <- length(tb$edge_len)
    b_bits <- build_branch_bits_u64_cpp(
      bits_raw      = sl$bits_raw,
      n_cells_d     = as.numeric(sl$n_valid_cells),
      n_sp          = sl$n_species,
      edge_bits_raw = tb$edge_bits,
      n_edges       = n_edges_used,
      n_threads     = nt
    )
    # Preserve exact zero-length branches & relative positive lengths via common scaling (no 1e-9 floor!)
    el_raw <- as.numeric(tb$edge_len)
    max_el <- if (any(el_raw > 0)) max(el_raw) else 1.0
    bw <- el_raw / max_el
    if (!is.null(sp_weights)) {
      edge_slice <- structure(
        list(
          bits_raw      = tb$edge_bits,
          n_valid_cells = as.integer(n_edges_used),
          n_species     = as.integer(sl$n_species),
          n_sp_words    = as.integer((sl$n_species + 63L) %/% 64L),
          species       = sl$species,
          grid_meta     = NULL,
          cell_area_km2 = rep(1.0, n_edges_used),
          source        = list(type = "edge_bits")
        ),
        class = "biodiv_slice"
      )
      m_e <- fastbiodiv::biodiv_unpack(edge_slice)
      cl_w <- as.numeric((m_e %*% sw) / pmax(1, rowSums(m_e)))
      bw <- bw * cl_w
    }
    res <- prioritize_core_area_cpp(
      bits_raw    = b_bits,
      n_cells_d   = as.numeric(sl$n_valid_cells),
      n_sp        = n_edges_used,
      sp_weights  = bw,
      cell_cost   = cc,
      locked_in   = lk,
      rule_code   = if (rule == "caz") 0L else 1L,
      abf_z       = as.numeric(abf_z),
      warp_factor = wf,
      n_threads   = nt
    )

    # Zero-copy C++ bitset 0..100% evolutionary history (PD) representation curve
    # using the EXACT same occupied-cell denominator as res$curves!
    phylo_curves <- prioritize_phylo_curves_cpp(
      b_bits_raw    = b_bits,
      n_cells_d     = as.numeric(sl$n_valid_cells),
      n_edges       = n_edges_used,
      edge_len      = el_raw,
      removal_order = res$removal_order
    )
    phylo_targets <- phylo_curves[phylo_curves$pct_protected %in% c(10, 30, 50), , drop = FALSE]
    rownames(phylo_targets) <- NULL
  } else {
    res <- prioritize_core_area_cpp(
      bits_raw    = sl$bits_raw,
      n_cells_d   = as.numeric(sl$n_valid_cells),
      n_sp        = sl$n_species,
      sp_weights  = sw,
      cell_cost   = cc,
      locked_in   = lk,
      rule_code   = if (rule == "caz") 0L else 1L,
      abf_z       = as.numeric(abf_z),
      warp_factor = wf,
      n_threads   = nt
    )
  }

  curves <- res$curves
  targets <- curves[curves$pct_protected %in% c(10, 30, 50), , drop = FALSE]
  rownames(targets) <- NULL

  r_out <- if (isTRUE(as_raster) && !is.null(sl$grid_meta)) {
    fastbiodiv::biodiv_to_raster(res$rank_01, sl, layer_names = paste0("priority_", rule, if (has_tree) "_phylo" else ""))
  } else NULL

  pz_in <- NULL
  if (isTRUE(export_prioritizr) && !is.null(sl$grid_meta)) {
    pz_in <- build_prioritizr_bundle()
  }

  out_pr <- structure(
    list(
      priority_rank     = res$rank_01,
      removal_order     = res$removal_order,
      curves            = curves,
      targets           = targets,
      phylo_curves      = phylo_curves,
      phylo_targets     = phylo_targets,
      raster            = r_out,
      prioritizr_inputs = pz_in,
      metadata          = list(
        rule = rule, phylogenetic = has_tree, n_edges = n_edges_used,
        abf_z = abf_z, warp_factor = wf, export_only = FALSE,
        export_prioritizr = !is.null(pz_in),
        n_locked_in = if (length(lk) > 0L) sum(lk) else 0L,
        n_cells = sl$n_valid_cells, n_valid_cells = sl$n_valid_cells,
        n_occupied_cells = sum(is.finite(res$rank_01)), n_species = sl$n_species
      )
    ),
    class = "biodiv_priority"
  )
  .fc_attach_meta(
    out_pr,
    function_name = "biodiv_prioritize",
    n_threads = nt,
    extra = list(
      rule = rule,
      phylogenetic = has_tree,
      export_prioritizr = !is.null(pz_in),
      export_only = FALSE
    )
  )
}

#' @export
print.biodiv_priority <- function(x, ...) {
  if (isTRUE(x$metadata$export_only)) {
    cat(sprintf("<biodiv_priority> export_only=TRUE (prioritizr bundle | %d cells | %d spp | locked_in=%d cells)\n",
                x$metadata$n_cells, x$metadata$n_species, x$metadata$n_locked_in))
    return(invisible(x))
  }
  is_ph <- isTRUE(x$metadata$phylogenetic)
  unit_lbl <- if (is_ph) "branches" else "spp"
  n_feat <- if (is_ph) x$metadata$n_edges else x$metadata$n_species
  cat(sprintf("<biodiv_priority> rule='%s' (warp=%d | locked_in=%d cells | %d %s)\n",
              toupper(x$metadata$rule), x$metadata$warp_factor, x$metadata$n_locked_in, n_feat, unit_lbl))
  for (i in seq_len(nrow(x$targets))) {
    r <- x$targets[i, ]
    cat(sprintf("  Top %2.0f%% area: mean_rep=%5.1f%% | median_rep=%5.1f%% | min_rep=%5.1f%% | %s>=30%%=%d/%d\n",
                r$pct_protected, 100 * r$mean_prop, 100 * r$median_prop, 100 * r$min_prop,
                unit_lbl, r$n_spp_ge_30pct, n_feat))
  }
  invisible(x)
}

#' @export
summary.biodiv_priority <- function(object, ...) {
  if (!is.null(object$targets)) {
    return(object$targets)
  }
  data.frame(
    rule        = as.character(object$metadata$rule)[1L],
    export_only = isTRUE(object$metadata$export_only),
    n_cells     = as.integer(object$metadata$n_cells)[1L],
    n_species   = as.integer(object$metadata$n_species)[1L],
    n_locked_in = as.integer(object$metadata$n_locked_in)[1L],
    stringsAsFactors = FALSE
  )
}
