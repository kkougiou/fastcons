# fastcons <img src="man/figures/logo.png" align="right" height="138" alt="fastcons hex logo" />

**Website:** [kkougiou.github.io/fastcons](https://kkougiou.github.io/fastcons/) · [Get started](https://kkougiou.github.io/fastcons/articles/fastcons.html) · [Reference](https://kkougiou.github.io/fastcons/reference/index.html) · [Benchmarks](https://kkougiou.github.io/fastcons/BENCHMARKS.html) · [ESM-verse Hub](https://kkougiou.github.io/esmverse/)

`fastcons` provides `19` compiled C++17 / OpenMP functions for climate and biotic velocity, minimum climate exposure, functional refugia, landscape resistance and connectivity, preliminary IUCN range screening, full-phylogeny `EDGE2`, and spatial conservation prioritisation. It works natively with `terra::SpatRaster`, `sf`, `ape::phylo`, and `fastbiodiv` range cubes.

## Key Capabilities

- **Climate velocity & refugia:** gradient, analogue, multidimensional, and barrier-routed climate velocity (`biodiv_climate_velocity()`, `biodiv_mce()`), climate stability and representativeness (`biodiv_climate_stability()`, `biodiv_climate_rep()`), and biotic/functional refugia (`biodiv_functional_refugia()`, `biodiv_refugia_index()`).
- **Landscape connectivity:** resistance transforms (`biodiv_suitability_to_resistance()`), patch graphs (`IIC`, `PC`, `dPC`), least-cost corridors, Kirchhoff circuit solves, and moving-window Omniscape (`biodiv_connectivity()`).
- **Conservation screening & prioritisation:** preliminary IUCN Criterion B / A3c screening (`biodiv_iucn_critb()`, `biodiv_iucn_projected()`), full-tree `EDGE2` (`biodiv_edge()`), Zonation-style CAZ/ABF ranking (`biodiv_prioritize()`), and `prioritizr` export/MILP comparison helpers (`cons_audit_milp_solution()`).

## Workflow Architecture

<a href="https://kkougiou.github.io/fastcons/reference/figures/fastcons_architecture.svg" target="_blank" rel="noopener" title="Open full-resolution vector schematic in a new tab">
<img src="man/figures/fastcons_architecture.svg" class="esm-hero-diagram" alt="Six-stage workflow architecture of fastcons 1.3.1 covering gradient, analogue, multidimensional, and barrier-routed climate velocity, climate stability, reserve representativeness, and functional refugia, Keeley suitability-to-resistance curves and IIC/PC/dPC patch graphs, Kirchhoff circuit theory and moving-window Omniscape, preliminary IUCN Criterion B and A3c screening plus full-phylogeny EDGE2, and Zonation-style CAZ and ABF complementarity prioritisation with MILP incumbent verification" width="100%" />
</a>

## Installation

Install from R-universe (**R >= 4.4.0**; pre-built binaries avoid local compilation):

```r
install.packages("fastcons", repos = c(
  "https://kkougiou.r-universe.dev", "https://cloud.r-project.org"
))
```

<details>
<summary>Alternative installation (GitHub source, platform tools, and release archives)</summary>

**GitHub source (once public; install `fastbiodiv` first):**

```r
install.packages("remotes", repos = "https://cloud.r-project.org")
cran <- "https://cloud.r-project.org"
remotes::install_github("kkougiou/fastbiodiv@main", repos = cran, upgrade = "never")
remotes::install_github("kkougiou/fastcons@main", repos = cran, upgrade = "never")
```

**Source-build tools:** Windows requires Rtools matching your R version; macOS requires Xcode Command Line Tools and matching GNU Fortran (`gfortran`); Linux requires R development headers, `make`, a C++17 compiler, Fortran, and GDAL/GEOS/PROJ/UDUNITS libraries for `terra` and `sf`.

**Archived release tarballs (`fastcons 1.3.1`):** Download the `R CMD build` source archives from the [GitHub releases](https://github.com/kkougiou/fastcons/releases) or Zenodo records, verify checksums, install CRAN prerequisites first, and install in dependency order:

```r
install.packages(c("Rcpp", "ape", "sf", "terra"), repos = "https://cloud.r-project.org")
install.packages("path/to/fastbiodiv_2.3.1.tar.gz", repos = NULL, type = "source")
install.packages("path/to/fastcons_1.3.1.tar.gz", repos = NULL, type = "source")
```

**Experimental functions:** `cons_audit_milp_solution()` and `cons_compare_caz_milp()` are experimental and their interfaces may evolve.

</details>

## Minimal Example

Classify dispersal-constrained functional refugia for the 12-species simulated Crete Virtual Flora under `SSP585` and map the dominant class over 250 m relief (requires `esmverse` and `fastrelief`: `install.packages("esmverse", repos = c("https://kkougiou.r-universe.dev", "https://cloud.r-project.org"))`, or see the [full suite installation](https://kkougiou.github.io/esmverse/#installation); a self-contained quickstart requiring zero external datasets is in [Get started](https://kkougiou.github.io/fastcons/articles/fastcons.html)):

```r
library(fastcons)
library(fastrelief)
library(esmverse)
library(terra)

env <- crete_load_env(include_relief = TRUE)
data("crete_community_probs", "crete_boundary", "crete_reserves", package = "esmverse")

tmpl <- env$current[[1L]]
mk_comm <- function(mat) {
  do.call(c, lapply(seq_len(ncol(mat)), function(j) {
    r <- rast(tmpl)
    vals <- rep(NA_real_, ncell(r))
    vals[crete_community_probs$cells] <- mat[, j]
    values(r) <- vals
    names(r) <- colnames(mat)[j]
    r
  }))
}

cur_bin <- (mk_comm(crete_community_probs$present) >= 0.45) * 1L
fut_bin <- (mk_comm(crete_community_probs$future_ssp585) >= 0.45) * 1L
func_ref <- biodiv_functional_refugia(
  cur_bin, list(ssp585 = fut_bin), dispersal_km_yr = 0.30, dt_yr = 70,
  weights = "we", n_threads = 1L
)

rel <- biodiv_relief(
  env$relief, relief_style = "hypso_swiss", sea_style = "coastal",
  z_factor = 3.2, shade_k = c(0.24, 0.92), local_relief_radius_m = 3000, n_threads = 1L
)
cls_r <- func_ref$consensus[["0.3"]][["modal_class"]]
num_r <- rast(cls_r)
values(num_r) <- as.integer(values(cls_r, mat = FALSE))

biodiv_map_categorical(
  num_r, class_codes = 0:4,
  class_labels = c("Unoccupied", "In situ", "Stepping stone", "Ex situ", "Lost isolated"),
  class_colours = c("#DCDAD2", "#1B7837", "#E69F00", "#2B83BA", "#B2182B"),
  relief = rel, boundary = crete_boundary, overlay_polys = crete_reserves,
  overlay_alpha = 0.66, legend_title = "Dominant functional refugium class (0.30 km/yr)",
  n_threads = 1L
)$plot
```

<img src="man/figures/fastcons_quickstart_preview.svg" alt="Swiss-style Imhof 250 m relief map of Crete showing dominant functional refugia classes under SSP585 at 0.30 km per year dispersal across the 12-species virtual flora, highlighting in situ refugia on Lefka Ori, Mt. Psiloritis, and Mt. Dikti surrounded by stepping-stone and lost-isolated margins with synthetic reserve boundaries" width="100%" />

*Crete functional-refugia plate produced above (simulated distributions and reserves over 250 m topography derived from Copernicus WorldDEM™-90).*

## Ecosystem & Benchmarks

`fastcons` builds upon and interoperates with established conservation tools (including `prioritizr`, `VoCC`, `climateStability`, `enmSdmX`, `gdistance`, `Circuitscape.jl`, `Omniscape.jl`, `phyloregion`, `phylospatial`, `ConR`, and `red`) and is not intended to replace them. Use `prioritizr` directly for exact MILP reserve formulations (`biodiv_prioritize(export_prioritizr = TRUE)` prepares aligned inputs for it), and `Circuitscape.jl` / `Omniscape.jl` for continental-scale multigrid connectivity.

Reproducible runtime, memory, and numerical agreement benchmarks are documented in [BENCHMARKS.md](BENCHMARKS.md). Full software acknowledgements and primary references live in [REFERENCES.md](REFERENCES.md) and can be generated directly from result objects via `esmverse::esmverse_cite()`.

## Documentation

- [Package website](https://kkougiou.github.io/fastcons/) · [Get started](https://kkougiou.github.io/fastcons/articles/fastcons.html)
- [1. Climate velocity, minimum exposure, and functional refugia](https://kkougiou.github.io/fastcons/articles/01-velocity-mce-and-refugia.html)
- [2. Landscape resistance, patch graphs, circuits, and Omniscape](https://kkougiou.github.io/fastcons/articles/02-connectivity-circuits-and-corridors.html)
- [3. Preliminary IUCN screening, EDGE2, and spatial prioritisation](https://kkougiou.github.io/fastcons/articles/03-iucn-edge2-and-prioritization.html)
- [Function Reference](https://kkougiou.github.io/fastcons/reference/index.html) · [Changelog](https://kkougiou.github.io/fastcons/news/index.html) · [Benchmarks](https://kkougiou.github.io/fastcons/BENCHMARKS.html) · [References](REFERENCES.md)

## Data Attribution & Licence

Example Crete topography loaded via `esmverse::crete_load_env()` uses modified Copernicus data; all species distributions, phylogenies, climate projections, IUCN labels, and reserve polygons in examples and articles are simulated teaching datasets.

produced using Copernicus WorldDEM™-90 © DLR e.V. 2010-2014 and © Airbus Defence and Space GmbH 2014-2018 provided under COPERNICUS by the European Union and ESA; all rights reserved.

The organisations in charge of the Copernicus programme by law or by delegation do not incur any liability for any use of the Copernicus WorldDEM™-90.

GPL-3 covers the package code. The Copernicus licence governs the elevation data and their derivatives. If you grant others the right to distribute the original or modified data or communicate them to the public, you must bind them to Article 6(a)–(d), including the applicable source and liability notices and the prohibition on implying official endorsement.

Licensed under **GNU GPL v3.0 only** (`GPL-3` / SPDX `GPL-3.0-only`). See `inst/COPYRIGHTS` for third-party notices.
