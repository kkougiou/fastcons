# fastcons 1.3.1

* Added an overflow guard for huge finite Mahalanobis distances (`> 1e150`)
  in the internal `sigma` dissimilarity conversion helpers.
* Clarified methodological scope and parameter conventions across function
  help, README, and website guides: linear `1 - minmax(deviation)` scaling in
  `biodiv_climate_stability()` (distinct from `climateStability`'s reciprocal
  transform), the local uniform-quintile monotone spline `GE2` uncertainty
  sampler in `biodiv_edge(method = "edge2")`, `exact_per_cell = FALSE` default
  bin-centroid search in MCE/MED, explicit `cost`-to-`x` field mapping for
  `$prioritizr_inputs`, the `1e-9 * sum` tie-perturbation term in CAZ,
  spherical-degree step approximations with `0.05` polar clamp on geographic
  connectivity grids, nearest-attainable prefix matching in
  `cons_compare_caz_milp()`, and `enmSdmX` distribution-mode velocity
  attribution.
* Added `REFERENCES.md`, attached `esmverse_meta_v1` metadata to
  `biodiv_climate_stability()` and `biodiv_prioritize()` outputs for exact
  citation routing, and updated `inst/COPYRIGHTS` with exact embedded font
  records, base R HCL Batlow attribution, and Copernicus WorldDEM(TM)-90
  credits.

# fastcons 1.3.0

* `cons_audit_milp_solution()` (experimental) reports a 12-field verification of the
  incumbent solution and its SSP lineage.
* `cons_compare_caz_milp()` (experimental) reports `top30_jaccard` and
  `area_matched_jaccard` separately and identifies cases where mandatory
  planning units alone exceed the area budget.

# fastcons 1.2.0

- Biotic velocity and refugia calculations reuse each directed traversal across output windows. A bounded disk buffer limits the memory needed for intermediate results.

# fastcons 1.1.1

- Updated package citation and attribution metadata.

# fastcons 1.1.0

- Circuit connectivity shares grounded voltage solutions within each component. The pairwise solver remains selectable.
- Added multivariate climate velocity, minimum exposure paths, climate stability and polygon climate representativeness.
- Added pixel and distribution biotic velocity and functional climate refugia, including dispersal thresholds and climate-model consensus.

# fastcons 1.0.0

- Separated the conservation analyses from fastbiodiv. The extracted implementations reproduced the original numerical outputs.
- Added a standalone package for connectivity, climate velocity, preliminary range screening, evolutionary distinctiveness and conservation prioritisation.
