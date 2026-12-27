# Provenance: copied from fastbiodiv@63b61f4 R/cube_io.R:5-22.
# Internal helper: resolve projected linear unit (metres per CRS unit), rejecting missing/unresolved units
.fc_projected_linear_unit_m <- function(r, context = "Projected SpatRaster") {
  if (isTRUE(terra::is.lonlat(r))) return(NA_real_)
  crs_s <- tryCatch(as.character(terra::crs(r))[1L], error = function(e) "")
  if (is.na(crs_s) || !nzchar(trimws(crs_s))) {
    stop(sprintf(
      "%s has an empty CRS; cannot resolve metric linear units. Assign a valid projected CRS or pass explicit `cell_area_km2`.",
      context
    ), call. = FALSE)
  }
  lu <- suppressWarnings(tryCatch(as.numeric(terra::linearUnits(r))[1L], error = function(e) NA_real_))
  if (!is.finite(lu) || lu <= 0) {
    stop(sprintf(
      "%s has unresolved or non-positive linear units (%s); assign a projected CRS with explicit linear units or pass explicit `cell_area_km2`.",
      context, as.character(lu)
    ), call. = FALSE)
  }
  lu
}

# Provenance: copied from fastbiodiv@63b61f4 R/cube_io.R:25-100.
# Internal C1 helper: unified spatial-grid geometry, strict linearUnits, and cell areas
.fc_grid_metrics <- function(r,
                             valid_cells = NULL,
                             cell_area_km2 = NULL,
                             context = "SpatRaster",
                             compute_area = TRUE) {
  r1 <- r[[1L]]
  H <- terra::nrow(r1)
  W <- terra::ncol(r1)
  nc_tot <- terra::ncell(r1)
  ext_v <- as.vector(terra::ext(r1))
  crs_s <- terra::crs(r1)
  res_v <- as.numeric(terra::res(r1))
  is_ll <- isTRUE(terra::is.lonlat(r1))

  if (is_ll) {
    y_rows <- terra::yFromRow(r1, seq_len(H))
    dy_m <- res_v[2L] * 111320.0
    dx_row_m <- res_v[1L] * 111320.0 * pmax(0.05, cos(y_rows * pi / 180.0))
    lu <- NA_real_
  } else if (is.null(cell_area_km2)) {
    lu <- .fc_projected_linear_unit_m(r1, context = context)
    dy_m <- res_v[2L] * lu
    dx_row_m <- rep(res_v[1L] * lu, H)
  } else {
    lu <- suppressWarnings(tryCatch(as.numeric(terra::linearUnits(r1))[1L], error = function(e) NA_real_))
    if (!is.finite(lu) || lu <= 0) lu <- NA_real_
    dy_m <- if (is.finite(lu)) res_v[2L] * lu else NA_real_
    dx_row_m <- if (is.finite(lu)) rep(res_v[1L] * lu, H) else rep(NA_real_, H)
  }

  area_vec <- NULL
  area_mode <- NULL
  if (isTRUE(compute_area)) {
    n_out <- if (is.null(valid_cells)) nc_tot else length(valid_cells)
    if (is.null(cell_area_km2)) {
      if (is_ll) {
        cs <- terra::values(terra::cellSize(r1, unit = "km"), mat = FALSE)
        area_vec <- if (is.null(valid_cells)) as.numeric(cs) else as.numeric(cs[valid_cells])
        area_mode <- "geographic_per_cell"
      } else {
        a_one <- (dx_row_m[1L] * dy_m) / 1e6
        area_vec <- rep(a_one, n_out)
        area_mode <- "projected_constant"
      }
    } else if (length(cell_area_km2) == 1L) {
      area_vec <- rep(as.numeric(cell_area_km2), n_out)
      area_mode <- "user_scalar"
    } else if (length(cell_area_km2) == n_out) {
      area_vec <- as.numeric(cell_area_km2)
      area_mode <- "user_vector"
    } else {
      stop(sprintf(
        "`cell_area_km2` length (%d) must be 1 or match target cell count (%d).",
        length(cell_area_km2), n_out
      ), call. = FALSE)
    }
    if (any(!is.finite(area_vec) | area_vec <= 0)) {
      stop("`cell_area_km2` must contain strictly positive finite values.", call. = FALSE)
    }
  }

  list(
    H             = as.integer(H),
    W             = as.integer(W),
    ncell         = as.double(nc_tot),
    ext           = ext_v,
    crs           = crs_s,
    res_xy        = res_v,
    is_lonlat     = is_ll,
    linear_unit_m = lu,
    dx_row_m      = as.numeric(dx_row_m),
    dy_m          = as.numeric(dy_m),
    area_km2      = area_vec,
    area_mode     = area_mode
  )
}

# Provenance: copied from fastbiodiv@63b61f4 R/cube_io.R:147-161.
# Internal C6 helper: evaluate expr with deterministic seed while restoring caller .Random.seed
.fc_with_seed <- function(seed, expr) {
  has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (has_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  on.exit({
    if (has_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(as.integer(seed))
  force(expr)
}

# Provenance: copied from fastbiodiv@63b61f4 R/cube_io.R:300-311.
# Internal helper: construct a template SpatRaster from grid_meta
.fc_template_from_meta <- function(gm) {
  if (is.null(gm) || is.null(gm$nrow) || is.null(gm$ncol) || is.null(gm$ext)) {
    stop("`grid_meta` is missing required fields (`nrow`, `ncol`, `ext`).", call. = FALSE)
  }
  e <- as.numeric(gm$ext)
  terra::rast(
    nrows = as.integer(gm$nrow),
    ncols = as.integer(gm$ncol),
    xmin = e[1L], xmax = e[2L], ymin = e[3L], ymax = e[4L],
    crs = if (!is.null(gm$crs)) gm$crs else ""
  )
}

# Provenance: copied from fastbiodiv@63b61f4 R/alpha_beta.R:2-63.
# Internal helper: validate phylo tree, prune to species_vec, and build packed edge descendant bitsets
.fc_prepare_tree_bits <- function(tree, species_vec) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  on.exit({
    if (!had_seed) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
    } else {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    }
  }, add = TRUE)
  if (!inherits(tree, "phylo")) stop("`tree` must be an `ape::phylo` object.", call. = FALSE)
  if (is.null(tree$edge.length) || any(!is.finite(tree$edge.length)) || any(tree$edge.length < 0)) {
    stop("`tree` must have finite non-negative branch lengths (`edge.length`).", call. = FALSE)
  }
  if (length(unique(species_vec)) < 2L) {
    stop("Phylogenetic calculations with `tree` require at least 2 distinct species in `x`.", call. = FALSE)
  }
  .fc_check_keys(tree$tip.label, "tree tip labels")
  .fc_check_keys(species_vec, "species IDs")
  miss <- setdiff(species_vec, tree$tip.label)
  if (length(miss) > 0L) {
    stop(sprintf("Species missing from `tree`: %s", paste(utils::head(miss, 10L), collapse = ", ")),
         call. = FALSE)
  }
  if (length(tree$tip.label) == length(unique(species_vec)) && all(tree$tip.label %in% species_vec)) {
    phy <- tree
  } else {
    phy <- ape::keep.tip(tree, species_vec)
  }
  if (is.null(phy) || !inherits(phy, "phylo") || length(phy$tip.label) < 2L) {
    stop("Pruning `tree` to species in `x` yielded fewer than 2 tips; phylogenetic calculations require at least 2 matched species.",
         call. = FALSE)
  }
  if (sum(phy$edge.length) <= 0) {
    stop("Pruned `tree` has zero total branch length.", call. = FALSE)
  }

  nt <- length(phy$tip.label)
  nn <- phy$Nnode
  # Map tip index in phy -> 1-based species index in species_vec
  tip_to_sp <- match(phy$tip.label, species_vec)
  desc <- vector("list", nt + nn)
  for (i in seq_len(nt)) desc[[i]] <- tip_to_sp[i]

  po <- ape::reorder.phylo(phy, "postorder")$edge
  for (r in seq_len(nrow(po))) {
    p <- po[r, 1L]; ch <- po[r, 2L]
    desc[[p]] <- c(desc[[p]], desc[[ch]])
  }

  n_edges <- nrow(phy$edge)
  edge_desc <- lapply(seq_len(n_edges), function(ei) desc[[phy$edge[ei, 2L]]])
  ebits <- pack_edge_desc_u64_cpp(edge_desc, length(species_vec))
  list(
    phy         = phy,
    edge_bits   = ebits,
    edge_len    = as.numeric(phy$edge.length),
    tip_to_sp0  = as.integer(tip_to_sp - 1L),
    po_parent0  = as.integer(po[, 1L] - 1L),
    po_child0   = as.integer(po[, 2L] - 1L),
    edge_child0 = as.integer(phy$edge[, 2L] - 1L),
    n_nodes     = as.integer(nt + nn)
  )
}
