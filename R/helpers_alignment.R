##============================================================================##
## Spatial and taxonomic correspondence ----
##============================================================================##

#' Check that a key identifies exactly one row before matching.
#' The original spelling and order of all keys are retained.
#' @noRd
.fc_check_keys <- function(keys, label, expected = length(keys)) {
  if (
    !is.character(keys) ||
      !is.null(dim(keys)) ||
      length(keys) != expected ||
      !length(keys) ||
      anyNA(keys) ||
      any(!nzchar(trimws(keys))) ||
      anyDuplicated(keys)
  ) {
    stop(label, " must be unique, non-missing and non-blank.", call. = FALSE)
  }
}

#' Validate site correspondence before subtracting two EDGE surfaces.
#' Sparse cell IDs remain doubles so distinct large IDs cannot collapse to NA.
#' @noRd
.fc_check_edge_support <- function(current, future) {
  .fc_check_keys(future$species, "fut_cube species IDs", future$n_species)
  if (
    current$n_valid_cells != future$n_valid_cells ||
      !identical(current$species, future$species)
  ) {
    stop(
      "`cube` and `fut_cube` must share identical valid cells and species order.",
      call. = FALSE
    )
  }

  # Unreferenced matrices have only positional support.
  a <- current$grid_meta
  b <- future$grid_meta
  if (is.null(a) && is.null(b)) {
    return(invisible(NULL))
  }
  if (is.null(a) || is.null(b)) {
    stop(
      "`cube` and `fut_cube` cannot mix spatial and non-spatial inputs.",
      call. = FALSE
    )
  }

  # Check complete grid metadata even for slices produced by earlier versions.
  for (grid in list(a, b)) {
    dims <- c(grid$nrow, grid$ncol)
    if (
      !is.numeric(dims) ||
        length(dims) != 2L ||
        any(!is.finite(dims)) ||
        any(dims < 1 | dims != floor(dims))
    ) {
      stop("Both cubes need positive integer grid dimensions.", call. = FALSE)
    }
    bounds <- as.numeric(grid$ext)
    if (
      length(bounds) != 4L ||
        any(!is.finite(bounds)) ||
        bounds[1] >= bounds[2] ||
        bounds[3] >= bounds[4]
    ) {
      stop("Both cubes need a finite, ordered grid extent.", call. = FALSE)
    }
    ids <- grid$valid_cells
    if (
      !is.numeric(ids) ||
        !is.null(dim(ids)) ||
        length(ids) != current$n_valid_cells ||
        any(!is.finite(ids)) ||
        any(ids != floor(ids) | ids < 1 | ids > min(prod(dims), 2^53)) ||
        anyDuplicated(ids)
    ) {
      stop("Both cubes need one unique, valid cell ID per row.", call. = FALSE)
    }
    if (
      !is.character(grid$crs) ||
        length(grid$crs) != 1L ||
        is.na(grid$crs) ||
        !nzchar(trimws(grid$crs))
    ) {
      stop("Both spatial cubes need a defined CRS.", call. = FALSE)
    }
  }

  # Extents and ordered IDs are exact. Equivalent CRS encodings are allowed.
  if (a$nrow != b$nrow || a$ncol != b$ncol) {
    stop("`cube` and `fut_cube` grid dimensions differ.", call. = FALSE)
  }
  if (!identical(as.numeric(a$ext), as.numeric(b$ext))) {
    stop("`cube` and `fut_cube` extents differ.", call. = FALSE)
  }
  if (!isTRUE(terra::same.crs(a$crs, b$crs))) {
    stop("`cube` and `fut_cube` must have equivalent CRS.", call. = FALSE)
  }
  if (!identical(as.double(a$valid_cells), as.double(b$valid_cells))) {
    stop(
      "`cube` and `fut_cube` must share identical ordered valid cells.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Align named climate variables before choosing a velocity engine.
#' Concatenated unnamed terra layers often all carry the label lyr.1.
#' @noRd
.fc_align_climate <- function(cur, fut) {
  current <- names(cur)
  future <- names(fut)
  unnamed <- function(x) {
    !anyNA(x) && (all(!nzchar(trimws(x))) || all(x == "lyr.1"))
  }
  if (unnamed(current) && unnamed(future)) {
    return(fut)
  }

  .fc_check_keys(current, "cur layer names")
  .fc_check_keys(future, "fut layer names")
  if (!setequal(current, future)) {
    stop(
      "`cur` and `fut` must have the same climate layer names.",
      call. = FALSE
    )
  }
  if (identical(current, future)) {
    return(fut)
  }
  fut[[match(current, future)]]
}

#' Warn when a planar neighbourhood can miss a shorter dateline crossing.
#' Spherical searches and local projections handle longitude separately.
#' @noRd
.fc_check_planar_span <- function(grid, label) {
  if (
    isTRUE(terra::is.lonlat(grid)) &&
      terra::xmax(grid) - terra::xmin(grid) > 180
  ) {
    warning(
      label,
      " spans more than 180 degrees. Grid paths do not wrap at the antimeridian. ",
      "Use a suitable regional projected CRS for cross-dateline paths.",
      call. = FALSE
    )
  }
}

##============================================================================##
