# fastcons 1.3.1 Benchmarks & Parity Verification

`fastcons` compiles landscape connectivity (`IIC`/`PC`/`dPC`, least-cost corridors, Kirchhoff circuit theory, moving-window Omniscape), climate and biotic velocity, functional refugia, preliminary IUCN screening, full-phylogeny `EDGE2`, and Zonation-style complementarity prioritisation in C++17 with OpenMP on a unified `terra::SpatRaster`, `sf`, and `esm_cube` interface.

**Benchmark data and scripts**

This package includes no benchmark scripts. The underlying multi-package measurements and peak memory logs are not bundled with this package.

The timing and agreement summaries cover the conservation, scaling, national projection, circuit and velocity benchmarks. Work scope is tagged explicitly as **equal work** (identical inputs, mathematical formulations, and convergence criteria) or **task output** (workflows with distinct algorithmic traversal orders, such as greedy addition versus reverse-greedy removal). For the **locked ESM-verse v2.4.0 equal-work 1T microbenchmarks and Peak RSS** across shared suite engines (including the `7.21x` exact protected-area coverage and `3.58x` fragmentation benchmarks alongside `bivrfexact`, `fastesm`, and `fastbiodiv`), see [`fastbiodiv` Benchmarks](https://kkougiou.github.io/fastbiodiv/BENCHMARKS.html), [`fastesm` Benchmarks](https://kkougiou.github.io/fastesm/BENCHMARKS.html), and [`esmverse` Case Study 3](https://kkougiou.github.io/esmverse/articles/03-scaling-interop-and-benchmarks.html).

## 1. Matched Peer & Algorithmic Speedups

Primary sources: multi-replicate synthetic suite (prioritisation, full-tree EDGE and spatial EDGE, `n = 5` timed replicates after 1 warmup, C++17 + OpenMP with GCC 14.3.0) and the scaling study (`fastcons 1.1.0` superposition IC(0) versus pairwise Jacobi circuit solver).

| Task | Baseline / Peer | Scope | Baseline 1T | `fastcons` 1T | `fastcons` 8T | Speedup (1T / 8T) | Verified Agreement |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | :--- |
| CAZ prioritisation (`500` sites) | `phylospatial::ps_prioritize` 1.7.0 | Task output | 4.46 s | 19 ms | 49 ms | 235x / 89.6x | Spearman `rho = 0.953`; `1T == 8T` |
| Kirchhoff circuit (`1,024` cells, `60` terminals) | Internal pairwise Jacobi baseline (`1,770` vs `59` solves) | Equal work | 2.160 s | 0.080 s | - | 27.0x (1T) | `max rel err <= 1.46e-13`; `1T == 2T` |
| Full-tree `ED` + `EDGE` (`500` tips) | `phyloregion::EDGE` + `evol_distinct` 2.1.0 | Equal work | 15.2 ms | 0.76 ms | - | 19.9x (1T) | max&#124;diff EDGE&#124; = 0.00, max&#124;diff ED&#124; = 0.00 |
| Spatial `Sum_EDGE` (`500` tips, `10k x 80`) | `phyloregion::EDGE` + `Matrix` 2.1.0 | Equal work | 7.88 ms | 1.34 ms | 1.30 ms | 5.88x / 6.05x | max&#124;diff Sum_EDGE&#124; = 0.00; `1T == 8T` |

*Scope notes:* On `CAZ prioritisation (500 sites)`, `phylospatial::ps_prioritize()` greedily adds cells whereas `biodiv_prioritize(rule = "caz")` computes a reverse-greedy removal sequence; Spearman rank concordance (`rho = 0.953`) is reported descriptively, and single-threaded execution (`19 ms`) outperforms eight threads (`49 ms`) because thread synchronisation exceeds per-step arithmetic on a 500-site grid. On `Kirchhoff circuit`, `circuit_solver = "superposition_ic0"` shares grounded voltage solutions within each connected component (`59` linear solves for `60` terminals against `1,770` pairwise solves) and automatically falls back to `pairwise_jacobi` with an explicit warning whenever finite resistance contrast reaches `>= 1e9`.

## 2. Large-Grid Scale & National Showcase Timings

Primary sources: the scaling study (`fastcons 1.1.0` memory-profiled 150,000-cell scale checks) and the national climate projection study (1-km Greek national showcase, `138,859` equal-area `EPSG:3035` cells, `50` species).

| Workload | Grid / Problem Scale | Threads | Elapsed | Peak Working Set |
| :--- | :--- | ---: | ---: | ---: |
| Sparse biotic velocity (`biodiv_biotic_velocity`) | `150,000` cells x `1,500` taxa (`120,700` occupied slots/slice) | 2T | 0.050 s | 213 MB |
| Binned minimum climate exposure (`biodiv_mce`) | `150,000` projected cells, single temperature surface, 4 bins | 2T | 0.78 s | 282 MB |
| National CMIP6 velocity + 48-layer varpart + refugia | Greece `138,859` equal-area 1-km cells, `50` species | 8T | 9.74 s | - |
| National IUCN v16 / EDGE2 + CAZ + FRAGSTATS + PA coverage | Greece `138,859` equal-area 1-km cells, `50` species | 8T | 53.79 s | - |

## 3. Numerical Parity & Invariance Verification (Circuits, Exposure and Velocity)

The six checks below compare selected outputs with brute-force or analytical R oracles across disconnected graphs, high-contrast barriers (`1` to `1e15`), non-square grids with `NA` margins, and ill-conditioned reserve covariance matrices:

| Engine / Verification Check | Reference Oracle | Verified Parity |
| :--- | :--- | :--- |
| Kirchhoff `R_eff` & current (`a_disconnected` through `c_barrier_10000`) | Dense Cholesky & pairwise Jacobi-PCG | `max rel err <= 1.46e-13`; `1T == 2T` bit-identical |
| Extreme resistance barriers (`1e9`, `1e12`, `1e15`) | Dense Cholesky + guarded fallback | `max rel err <= 4.37e-14`; explicit fallback warning |
| `biodiv_mce()` exact mode & `biodiv_med()` path length | Brute-force Dijkstra | Cost `0.00e+00`; path length `<= 1.78e-15 km`; `1T == 2T` |
| `biodiv_biotic_velocity()` pixel & KD-tree engines | Brute-force nearest-cell search | `max abs diff = 0.00e+00`; identical `NA` mask |
| `biodiv_multidim_velocity()` adaptive lattice analogue | Exact linear scan | `max abs diff = 0.00e+00 km`; `O(N^2)` safety guard active |
| `biodiv_climate_rep()` Mahalanobis distance & shrinkage | Analytical `stats::mahalanobis()` | `max abs diff = 8.88e-16`; prevents ill-conditioned collapse |

## Attribution

All connectivity, climate-velocity, evolutionary-distinctiveness, and spatial-prioritisation frameworks belong to their original authors and upstream packages (`prioritizr`, `Circuitscape.jl`, `Omniscape.jl`, `VoCC`, `climateStability`, `phyloregion`, `phylospatial`, `gdistance`, `ConR`, and `red`). `esmverse::esmverse_cite()` selects method references from supported result objects and supplies software entries for ESM-verse packages. Cite the external comparators you use separately, following the [software and methods index](REFERENCES.md).
