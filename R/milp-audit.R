# Match first, then compute in the order of the original problem.
.cons_match_ids <- function(ids, reference, label) {
  valid <- function(x) is.character(x) && length(x) > 0L && !anyNA(x) &&
    all(nzchar(trimws(x))) && !anyDuplicated(x)
  if (!valid(ids) || !valid(reference) || !setequal(ids, reference)) {
    stop("Missing, duplicate or mismatched ", label, " IDs.", call. = FALSE)
  }
  match(reference, ids)
}

.cons_check_units <- function(units, selected) {
  if (!is.data.frame(units) || !all(c("pu_id", "eligible", "mandatory", "area_km2") %in% names(units)) ||
      !is.logical(units$eligible) || !is.logical(units$mandatory) ||
      !is.numeric(units$area_km2) || anyNA(units$eligible) || anyNA(units$mandatory) ||
      !any(units$eligible) || any(!is.finite(units$area_km2) | units$area_km2 <= 0) ||
      !is.finite(sum(units$area_km2))) stop("Invalid planning units or physical areas.")
  if (!is.logical(selected) || anyNA(selected) || length(selected) != nrow(units) ||
      any(selected & !units$eligible) || any(!selected & units$mandatory)) {
    stop("Incumbent violates eligible or mandatory support.")
  }
}

.cons_check_sources <- function(features, actual, sources, expected) {
  # Require both the original feature mapping and the solver input manifest.
  source_ids <- function(x) {
    id <- x[["source_id"]]
    if (is.null(id)) return(rep(NA_character_, nrow(x)))
    if (!is.character(id)) stop("Invalid source IDs.")
    id[!nzchar(trimws(id))] <- NA_character_
    id
  }
  planned <- source_ids(features)
  used <- source_ids(actual)
  if (any(planned != used, na.rm = TRUE)) stop("Feature source mismatch.")
  claims <- list(features[["ssp"]], actual[["ssp"]])
  for (claim in claims) {
    if (is.null(claim) || all(is.na(claim))) next
    if (!is.character(claim)) stop("Invalid feature SSP.")
    if (any(nzchar(claim) & claim != expected, na.rm = TRUE)) stop("Feature SSP mismatch.")
  }
  if (is.null(sources)) return(FALSE)
  if (!is.data.frame(sources)) stop("Invalid source manifest.")
  if (!nrow(sources) || is.null(sources$source_id)) return(FALSE)
  .cons_match_ids(sources$source_id, sources$source_id, "source")
  row <- match(ifelse(is.na(used), planned, used), sources$source_id)
  invariant <- sources[["invariant"]]
  if (is.null(invariant)) invariant <- rep(NA, nrow(sources))
  if (!is.logical(invariant)) stop("Invalid invariant flag.")
  invariant <- invariant[row]
  pathway <- sources[["ssp"]]
  if (is.null(pathway) || all(is.na(pathway))) pathway <- rep(NA_character_, nrow(sources))
  if (!is.character(pathway)) stop("Invalid source SSP.")
  pathway <- pathway[row]
  known <- !is.na(pathway) & nzchar(trimws(pathway))
  for (claim in claims) {
    if (is.null(claim) || all(is.na(claim))) next
    if (any(nzchar(claim) & (invariant | (known & claim != pathway)), na.rm = TRUE)) {
      stop("Feature SSP contradicts its source.")
    }
  }
  if (any(invariant & known, na.rm = TRUE)) stop("Invariant source has a specific SSP.")
  if (any(known & pathway != expected, na.rm = TRUE)) stop("Source SSP mismatch.")
  all(!is.na(planned) & !is.na(used) & !is.na(row) & !is.na(invariant) &
        (invariant | (known & !is.na(expected) & pathway == expected)))
}

#' Verify a feasible MILP incumbent against its planning problem
#'
#' @param sol List containing a named logical `selected` vector on all units,
#'   a solver-input `features` data frame with character `feature_id` and
#'   `source_id`, logical `feasible` and `solver_status` (optimal, feasible,
#'   timeout or time_limit). Optional fields are `achieved_gap`, `objective_value`,
#'   `runtime_sec` and logical `diagnostics_verified` from the solver record.
#' @param problem List with `units` (character pu_id, logical eligible and
#'   mandatory, positive area_km2), `features` (character feature_id, source_id
#'   and non-negative numeric target), and `amount`, a non-negative matrix
#'   with unit and feature IDs as dimnames in the same units as each target.
#'   The independent `sources` manifest maps unique source_id values to
#'   logical invariant and character ssp (missing for invariant inputs).
#' @param expected_ssp Single pathway identifier, matched exactly, or NULL.
#' @details Use stable identifiers for the actual input artefacts in both
#'   manifests. The verification inspects the supplied records and does not open rasters
#'   or re-solve the problem. A missing source link leaves the pathway
#'   unverified. A contradiction stops verification. Only an explicit optimum
#'   with verified diagnostics, objective and achieved gap is confirmed.
#'   Coverage targets may be soft. Their deficits are reported separately
#'   from solver feasibility. A zero target contributes no relative deficit.
#'   Lifecycle: experimental (added in v1.3.0 / ESM-verse v2.4.0).
#' @return A `cons_milp_audit` list with solver_status, achieved_gap,
#'   objective_value, runtime_sec, mean_shortfall, max_shortfall,
#'   n_unmet_targets, area_km2, area_pct, expected_ssp, pathway_verified
#'   and optimality_verified. Includes provisional status, units, coverage
#'   and excluded_features. Area percentage uses all eligible area.
#'   With no positive targets the two shortfall summaries are missing.
#' @examples
#' units <- data.frame(pu_id = c("A", "B"), eligible = TRUE,
#'                     mandatory = FALSE, area_km2 = c(2, 1))
#' features <- data.frame(feature_id = "rock", source_id = "map1", target = 2)
#' amount <- matrix(c(1, 2), 2, dimnames = list(units$pu_id, "rock"))
#' sources <- data.frame(source_id = "map1", invariant = TRUE, ssp = NA_character_)
#' problem <- list(units = units, features = features, amount = amount, sources = sources)
#' sol <- list(selected = c(A = FALSE, B = TRUE), features = features,
#'             feasible = TRUE, solver_status = "timeout")
#' cons_audit_milp_solution(sol, problem)
#' @export
cons_audit_milp_solution <- function(sol, problem, expected_ssp = NULL) {
  if (!is.list(sol) || !is.list(problem) || anyDuplicated(names(sol)) ||
      anyDuplicated(names(problem))) stop("Expected named solution and problem lists.")
  if (is.null(expected_ssp)) expected_ssp <- NA_character_
  if (!is.character(expected_ssp) || length(expected_ssp) != 1L ||
      (!is.na(expected_ssp) && !nzchar(trimws(expected_ssp)))) stop("Invalid expected SSP.")
  status <- sol[["solver_status"]]
  if (!isTRUE(sol[["feasible"]]) || !is.character(status) || length(status) != 1L ||
      !status %in% c("optimal", "feasible", "timeout", "time_limit")) {
    stop("A documented feasible incumbent is required.")
  }
  units <- problem[["units"]]
  features <- problem[["features"]]
  actual <- sol[["features"]]
  amount <- problem[["amount"]]
  selected <- sol[["selected"]]
  if (!is.data.frame(units) || !is.data.frame(features) || !is.data.frame(actual) ||
      !is.matrix(amount) || !is.numeric(amount) || any(!is.finite(amount) | amount < 0) ||
      !is.numeric(features[["target"]]) || any(!is.finite(features$target) | features$target < 0)) {
    stop("Invalid units, features, coverage matrix or targets.")
  }
  index <- .cons_match_ids(names(selected), units[["pu_id"]], "incumbent")
  selected <- unname(selected[index])
  .cons_check_units(units, selected)
  rows <- .cons_match_ids(rownames(amount), units$pu_id, "planning unit")
  cols <- .cons_match_ids(colnames(amount), features[["feature_id"]], "feature")
  ids <- .cons_match_ids(actual[["feature_id"]], features$feature_id, "solver feature")
  verified <- .cons_check_sources(features, actual[ids, , drop = FALSE],
                                  problem[["sources"]], expected_ssp)
  achieved <- colSums(amount[rows[selected], cols, drop = FALSE])
  if (any(!is.finite(achieved))) stop("Non-finite achieved coverage.")
  target <- features$target
  positive <- target > 0
  deficit <- rep(NA_real_, length(target))
  deficit[positive] <- pmax(0, target[positive] - achieved[positive]) / target[positive]
  area <- sum(units$area_km2[selected])
  units$selected <- selected
  diagnostic <- function(key) {
    value <- sol[[key]]
    if (is.null(value) || (length(value) == 1L && is.atomic(value) && is.na(value))) return(NA_real_)
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        (key != "objective_value" && value < 0)) stop("Invalid solver diagnostic ", key)
    unname(value)
  }
  gap <- diagnostic("achieved_gap")
  objective <- diagnostic("objective_value")
  optimal <- status == "optimal" && isTRUE(sol[["diagnostics_verified"]]) &&
    is.finite(gap) && is.finite(objective)
  result <- structure(list(
    solver_status = status, achieved_gap = gap, objective_value = objective,
    runtime_sec = diagnostic("runtime_sec"),
    mean_shortfall = if (any(positive)) mean(deficit[positive]) else NA_real_,
    max_shortfall = if (any(positive)) max(deficit[positive]) else NA_real_,
    n_unmet_targets = sum(deficit[positive] > 0), area_km2 = area,
    area_pct = 100 * (area / sum(units$area_km2[units$eligible])),
    expected_ssp = expected_ssp, pathway_verified = verified, optimality_verified = optimal,
    provisional = !optimal || !verified, feasible = TRUE, units = units,
    coverage = data.frame(feature_id = features$feature_id, target = target,
                          achieved = unname(achieved), shortfall = deficit),
    excluded_features = features$feature_id[!positive]
  ), class = "cons_milp_audit")
  .fc_attach_meta(result, function_name = "cons_audit_milp_solution")
}
