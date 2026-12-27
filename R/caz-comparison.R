#' Compare CAZ prefixes with the full verified MILP incumbent
#'
#' @param caz_rank Finite numeric vector named by eligible planning-unit ID.
#'   Higher ranks enter first. Ties use ascending character ID in radix order.
#' @param milp_sol A complete result of [cons_audit_milp_solution()]. The
#'   verified units supply the shared physical areas and mandatory selections.
#' @details Each prefix includes all mandatory units, even if they exceed
#'   the target. Among whole-unit prefixes, including the empty optional
#'   prefix, the nearest area wins. An exact tie favours the shorter prefix.
#'   The first target is 30 percent of all eligible area. The second is
#'   the selected area of the full incumbent. Lifecycle: experimental (added in
#'   v1.3.0 / ESM-verse v2.4.0).
#' @return A list with `top30_jaccard` and `area_matched_jaccard` (intersection
#'   area divided by union area, missing for an empty union), and two lists
#'   `top30` and `area_matched` reporting selected IDs, target and realised
#'   areas, residual (realised minus target), intersection and union in square
#'   kilometres, mandatory overrun and provisional status.
#' @examples
#' ids <- LETTERS[1:10]
#' units <- data.frame(pu_id = ids, eligible = TRUE, mandatory = FALSE, area_km2 = 1)
#' features <- data.frame(feature_id = "habitat", source_id = "map1", target = 2)
#' problem <- list(units = units, features = features,
#'                 amount = matrix(1, 10, dimnames = list(ids, "habitat")),
#'                 sources = data.frame(source_id = "map1", invariant = TRUE))
#' sol <- list(selected = stats::setNames(ids %in% c("A", "D"), ids),
#'             features = features, solver_status = "timeout", feasible = TRUE)
#' milp_chk <- cons_audit_milp_solution(sol, problem)
#' cons_compare_caz_milp(stats::setNames(10:1, ids), milp_chk)
#' @export
cons_compare_caz_milp <- function(caz_rank, milp_sol) {
  if (!inherits(milp_sol, "cons_milp_audit") || !isTRUE(milp_sol$feasible)) {
    stop("Supply a feasible audited MILP incumbent.")
  }
  units <- milp_sol$units
  .cons_check_units(units, units$selected)
  if (!is.numeric(caz_rank) || !is.null(dim(caz_rank)) || any(!is.finite(caz_rank))) {
    stop("Supply finite numeric CAZ ranks.")
  }
  units <- units[units$eligible, , drop = FALSE]
  ids <- units$pu_id
  ranks <- caz_rank[.cons_match_ids(names(caz_rank), ids, "eligible CAZ")]
  area <- units$area_km2
  chosen <- units$selected
  incumbent <- sum(area[chosen])
  if (!identical(incumbent, milp_sol$area_km2)) stop("Incumbent area differs from the audit.")
  required <- which(units$mandatory)
  optional <- which(!units$mandatory)
  optional <- optional[order(-ranks[optional], ids[optional], method = "radix")]
  fixed <- sum(area[required])
  prefix <- fixed + c(0, cumsum(area[optional]))
  provisional <- !isTRUE(milp_sol$optimality_verified) || !isTRUE(milp_sol$pathway_verified) ||
    !identical(milp_sol$provisional, FALSE) || !identical(milp_sol$solver_status, "optimal")

  compare <- function(target) {
    count <- which.min(abs(prefix - target)) - 1L
    index <- c(required, optional[seq_len(count)])
    keep <- seq_along(ids) %in% index
    realised <- sum(area[keep])
    intersection <- sum(area[keep & chosen])
    union <- sum(area[keep | chosen])
    list(selected = ids[index], target_km2 = target, realised_km2 = realised,
         residual_km2 = realised - target, mandatory_overrun = fixed > target,
         intersection_km2 = intersection, union_km2 = union,
         jaccard = if (union > 0) intersection / union else NA_real_,
         provisional = provisional)
  }

  top <- compare(0.30 * sum(area))
  matched <- compare(incumbent)
  result <- list(top30_jaccard = top$jaccard, area_matched_jaccard = matched$jaccard,
                 top30 = top, area_matched = matched)
  meta <- .fc_make_meta("cons_compare_caz_milp")
  meta$timestamp_utc <- NA_character_
  attr(result, "esmverse_meta") <- meta
  result
}
