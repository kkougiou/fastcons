#include <Rcpp.h>
#include "fc_named_result.h"
#include "fc_omp_guard.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace fb_circ {

static constexpr int DOT_CHUNK = 512;

// A cell ID must fit the R integer interface. Directed edge offsets can
// exceed that range even when every cell ID is representable.
static size_t checked_grid_cells(int rows, int columns, int directions) {
  if (rows < 1 || columns < 1) stop("Grid dimensions must be positive integers.");
  if (directions != 4 && directions != 8) stop("`directions` must be 4 or 8.");
  const size_t cells = fc::safe_mul_size(rows, columns, "Circuit grid");
  if (cells > static_cast<size_t>(std::numeric_limits<int>::max())) {
    stop("Circuit grid exceeds the signed integer cell index limit.");
  }
  const size_t edges = fc::safe_mul_size(cells, directions, "Circuit edge count");
  if (edges > std::vector<double>().max_size() || edges > std::vector<int>().max_size() ||
      edges > std::vector<size_t>().max_size()) {
    stop("Circuit edge count exceeds addressable CSR storage.");
  }
  return cells;
}

struct CSRGraph {
  int n = 0;
  std::vector<size_t> row_ptr;
  std::vector<int> col_idx;
  std::vector<double> edge_g;
  std::vector<double> diag;
};

struct PCGResult {
  int iterations = 0;
  bool converged = false;
  double kirchhoff_resid = 0.0;
  double g_scale = 1.0;
};

struct PCGWorkspace {
  std::vector<double> V_sc;
  std::vector<double> inv_d;
  std::vector<double> r;
  std::vector<double> z;
  std::vector<double> p;
  std::vector<double> Ap;
  std::vector<double> chunk_buf1;
  std::vector<double> chunk_buf2;

  void ensure_size(int n, int n_chunks) {
    const size_t sn = static_cast<size_t>(n);
    const size_t sc = static_cast<size_t>(n_chunks);
    if (V_sc.size() < sn) V_sc.resize(sn);
    if (inv_d.size() < sn) inv_d.resize(sn);
    if (r.size() < sn) r.resize(sn);
    if (z.size() < sn) z.resize(sn);
    if (p.size() < sn) p.resize(sn);
    if (Ap.size() < sn) Ap.resize(sn);
    if (chunk_buf1.size() < sc) chunk_buf1.resize(sc);
    if (chunk_buf2.size() < sc) chunk_buf2.resize(sc);
  }
};

// Overflow-safe, underflow-guarded edge conductance:
// algebraically identical to 2.0 / (dist * (ru + rv)) = 1.0 / (dist * (0.5 * ru + 0.5 * rv)).
static inline double edge_conductance(double ru, double rv, double dist) noexcept {
  if (!std::isfinite(ru) || !std::isfinite(rv) || ru <= 0.0 || rv <= 0.0) return 0.0;
  if (!std::isfinite(dist) || dist <= 0.0) return 0.0;
  const double r_mean = 0.5 * ru + 0.5 * rv;
  const double denom = dist * r_mean;
  if (!std::isfinite(denom) || denom <= 0.0) return 0.0;
  const double g = 1.0 / denom;
  return (std::isfinite(g) && g > 0.0) ? g : 0.0;
}

// Compute exact full-Laplacian Kirchhoff residual: max_u |(L V)_u - I_u| / max_u |I_u|
// Evaluated on power-of-2 scaled system (g_scale * L) * V_scaled = b for overflow-free accuracy.
// Grounded node `ground_idx` carries sink current `-sum_{u != ground} b[u]`.
static double compute_kirchhoff_residual(const CSRGraph& G,
                                         const double* V_scaled,
                                         double g_scale,
                                         const double* b,
                                         int ground_idx,
                                         double total_inj,
                                         double b_inf) noexcept {
  const int n = G.n;
  const size_t* row_ptr = G.row_ptr.data();
  const int* col_idx = G.col_idx.data();
  const double* edge_g = G.edge_g.data();
  const double* diag = G.diag.data();
  double max_err = 0.0;
  for (int u = 0; u < n; ++u) {
    const double vu = V_scaled[u];
    if (!std::isfinite(vu)) return std::numeric_limits<double>::infinity();
    double lv = (diag[u] * g_scale) * vu;
    const size_t p0 = row_ptr[u];
    const size_t p1 = row_ptr[u + 1];
    for (size_t p = p0; p < p1; ++p) {
      lv -= (edge_g[p] * g_scale) * V_scaled[col_idx[p]];
    }
    const double target_i = (u == ground_idx) ? (-total_inj) : b[u];
    const double err = std::fabs(lv - target_i);
    if (!std::isfinite(err)) return std::numeric_limits<double>::infinity();
    if (err > max_err) max_err = err;
  }
  const double denom = std::max(b_inf, std::fabs(total_inj));
  return (denom > 0.0) ? (max_err / denom) : max_err;
}

// Bit-deterministic Dirichlet-grounded Jacobi-PCG solver on a connected SPD component.
// Fused 3-sweep/iter engine inside a SINGLE persistent OpenMP parallel region:
// preserves exact DOT_CHUNK=512 serial chunk reductions (1T == 2T == 4T, 0.0 ULP),
// exact power-of-2 exponent scaling, and exact 200-iter residual refresh.
static PCGResult solve_jacobi_pcg(const CSRGraph& G,
                                  const std::vector<double>& b,
                                  int ground_idx,
                                  double tol,
                                  int max_iter,
                                  int nt,
                                  std::vector<double>& V,
                                  std::vector<double>* V_scaled_out = nullptr,
                                  PCGWorkspace* ws_opt = nullptr) {
  const int n = G.n;
  V.assign(static_cast<size_t>(n), 0.0);
  if (V_scaled_out) V_scaled_out->assign(static_cast<size_t>(n), 0.0);
  PCGResult res;
  if (n <= 1) {
    res.iterations = 0;
    res.converged = true;
    res.kirchhoff_resid = 0.0;
    res.g_scale = 1.0;
    return res;
  }

  const double* b_p = b.data();
  const size_t* row_ptr_p = G.row_ptr.data();
  const int* col_idx_p = G.col_idx.data();
  const double* edge_g_p = G.edge_g.data();
  const double* diag_p = G.diag.data();

  double total_inj = 0.0;
  double b_inf = 0.0;
  double max_diag = 0.0;
  for (int i = 0; i < n; ++i) {
    if (i == ground_idx) continue;
    const double bi = b_p[i];
    total_inj += bi;
    const double abi = std::fabs(bi);
    if (abi > b_inf) b_inf = abi;
    const double di = diag_p[i];
    if (std::isfinite(di) && di > max_diag) max_diag = di;
  }
  if (b_inf == 0.0) {
    res.iterations = 0;
    res.converged = true;
    res.kirchhoff_resid = 0.0;
    res.g_scale = 1.0;
    return res;
  }
  if (!std::isfinite(max_diag) || max_diag <= 0.0) {
    res.iterations = 0;
    res.converged = false;
    res.kirchhoff_resid = std::numeric_limits<double>::infinity();
    res.g_scale = 1.0;
    return res;
  }

  int g_exp = 0;
  std::frexp(max_diag, &g_exp);
  const int g_shift = std::max(-1000, std::min(1000, -g_exp));
  const double g_scale = std::ldexp(1.0, g_shift);
  res.g_scale = g_scale;

  const int n_chunks = 1 + (n - 1) / DOT_CHUNK;
  PCGWorkspace local_ws;
  PCGWorkspace& ws = ws_opt ? *ws_opt : local_ws;
  ws.ensure_size(n, n_chunks);

  double* V_sc_p = ws.V_sc.data();
  double* inv_d_p = ws.inv_d.data();
  double* r_p = ws.r.data();
  double* z_p = ws.z.data();
  double* p_p = ws.p.data();
  double* Ap_p = ws.Ap.data();
  double* c1_p = ws.chunk_buf1.data();
  double* c2_p = ws.chunk_buf2.data();

  const bool use_omp = (nt > 1 && n >= 2048);
  const double kirch_eps_floor = 10.0 * std::numeric_limits<double>::epsilon();

  double b_norm = 0.0;
  double rz_old = 0.0;
  double alpha = 0.0;
  double beta = 0.0;
  double kirch = std::numeric_limits<double>::infinity();
  int final_it = max_iter;
  bool conv = false;
  bool stop_flag = false;

  if (!use_omp) {
    // Zero-OpenMP-overhead fused 3-sweep/iter serial path with identical DOT_CHUNK=512 reductions
    double rr0 = 0.0;
    double rz0 = 0.0;
    for (int ch = 0; ch < n_chunks; ++ch) {
      const int i0 = ch * DOT_CHUNK;
      const int i1 = i0 + std::min(n - i0, DOT_CHUNK);
      double s_rr = 0.0;
      double s_rz = 0.0;
      for (int i = i0; i < i1; ++i) {
        V_sc_p[i] = 0.0;
        if (i == ground_idx) {
          inv_d_p[i] = 0.0;
          r_p[i] = 0.0;
          z_p[i] = 0.0;
          p_p[i] = 0.0;
          s_rr += 0.0;
          s_rz += 0.0;
        } else {
          const double d = diag_p[i] * g_scale;
          const double id = (d > 0.0 && std::isfinite(d)) ? (1.0 / d) : 0.0;
          const double ri = b_p[i];
          const double zi = id * ri;
          inv_d_p[i] = id;
          r_p[i] = ri;
          z_p[i] = zi;
          p_p[i] = zi;
          s_rr += ri * ri;
          s_rz += ri * zi;
        }
      }
      rr0 += s_rr;
      rz0 += s_rz;
    }
    b_norm = std::sqrt(rr0);
    rz_old = rz0;

    for (int it = 1; it <= max_iter; ++it) {
      // Sweep 1: SpMV + pAp chunked dot
      double pAp = 0.0;
      for (int ch = 0; ch < n_chunks; ++ch) {
        const int i0 = ch * DOT_CHUNK;
        const int i1 = i0 + std::min(n - i0, DOT_CHUNK);
        double s_pAp = 0.0;
        for (int u = i0; u < i1; ++u) {
          if (u == ground_idx) {
            Ap_p[u] = 0.0;
            s_pAp += p_p[u] * 0.0;
            continue;
          }
          double acc = (diag_p[u] * g_scale) * p_p[u];
          const size_t p0 = row_ptr_p[u];
          const size_t p1 = row_ptr_p[u + 1];
          for (size_t e = p0; e < p1; ++e) {
            const int v = col_idx_p[e];
            if (v != ground_idx) {
              acc -= (edge_g_p[e] * g_scale) * p_p[v];
            }
          }
          Ap_p[u] = acc;
          s_pAp += p_p[u] * acc;
        }
        pAp += s_pAp;
      }
      if (!std::isfinite(pAp) || pAp <= 0.0) {
        final_it = it;
        break;
      }
      alpha = rz_old / pAp;
      if (!std::isfinite(alpha)) {
        final_it = it;
        break;
      }

      // Sweep 2: V_sc/r update (+ periodic 200-iter refresh), z = inv_d * r, rr & rz_new chunked dots
      double rr = 0.0;
      double rz_new = 0.0;
      if (it % 200 != 0) {
        for (int ch = 0; ch < n_chunks; ++ch) {
          const int i0 = ch * DOT_CHUNK;
          const int i1 = i0 + std::min(n - i0, DOT_CHUNK);
          double s_rr = 0.0;
          double s_rz = 0.0;
          for (int i = i0; i < i1; ++i) {
            if (i != ground_idx) {
              V_sc_p[i] += alpha * p_p[i];
              const double ri = r_p[i] - alpha * Ap_p[i];
              r_p[i] = ri;
              const double zi = inv_d_p[i] * ri;
              z_p[i] = zi;
              s_rr += ri * ri;
              s_rz += ri * zi;
            } else {
              s_rr += r_p[i] * r_p[i];
              s_rz += r_p[i] * z_p[i];
            }
          }
          rr += s_rr;
          rz_new += s_rz;
        }
      } else {
        for (int i = 0; i < n; ++i) {
          if (i != ground_idx) V_sc_p[i] += alpha * p_p[i];
        }
        for (int ch = 0; ch < n_chunks; ++ch) {
          const int i0 = ch * DOT_CHUNK;
          const int i1 = i0 + std::min(n - i0, DOT_CHUNK);
          double s_rr = 0.0;
          double s_rz = 0.0;
          for (int u = i0; u < i1; ++u) {
            if (u == ground_idx) {
              r_p[u] = 0.0;
              s_rr += 0.0;
              s_rz += 0.0;
              continue;
            }
            double acc = (diag_p[u] * g_scale) * V_sc_p[u];
            const size_t p0 = row_ptr_p[u];
            const size_t p1 = row_ptr_p[u + 1];
            for (size_t e = p0; e < p1; ++e) {
              const int v = col_idx_p[e];
              if (v != ground_idx) {
                acc -= (edge_g_p[e] * g_scale) * V_sc_p[v];
              }
            }
            const double ri = b_p[u] - acc;
            r_p[u] = ri;
            const double zi = inv_d_p[u] * ri;
            z_p[u] = zi;
            s_rr += ri * ri;
            s_rz += ri * zi;
          }
          rr += s_rr;
          rz_new += s_rz;
        }
      }

      if (!std::isfinite(rr)) {
        final_it = it;
        break;
      }
      const double rel_l2 = (b_norm > 0.0) ? (std::sqrt(std::max(0.0, rr)) / b_norm) : 0.0;
      if (rel_l2 <= tol) {
        kirch = compute_kirchhoff_residual(G, V_sc_p, g_scale, b_p, ground_idx, total_inj, b_inf);
        if (std::isfinite(kirch) && (kirch <= tol || kirch <= kirch_eps_floor)) {
          conv = true;
          final_it = it;
          break;
        }
      }

      if (!std::isfinite(rz_new) || rz_old == 0.0) {
        final_it = it;
        break;
      }
      beta = rz_new / rz_old;
      if (!std::isfinite(beta)) {
        final_it = it;
        break;
      }

      // Sweep 3: p = z + beta * p
      for (int i = 0; i < n; ++i) {
        if (i != ground_idx) {
          p_p[i] = z_p[i] + beta * p_p[i];
        }
      }
      rz_old = rz_new;
    }
  } else {
    // SINGLE persistent OpenMP parallel region for the entire PCG solve (3 memory sweeps/iter)
#ifdef _OPENMP
#pragma omp parallel num_threads(nt)
#endif
    {
      // Initialization + initial b_norm & rz_old chunk sums
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (int ch = 0; ch < n_chunks; ++ch) {
        const int i0 = ch * DOT_CHUNK;
        const int i1 = i0 + std::min(n - i0, DOT_CHUNK);
        double s_rr = 0.0;
        double s_rz = 0.0;
        for (int i = i0; i < i1; ++i) {
          V_sc_p[i] = 0.0;
          if (i == ground_idx) {
            inv_d_p[i] = 0.0;
            r_p[i] = 0.0;
            z_p[i] = 0.0;
            p_p[i] = 0.0;
            s_rr += 0.0;
            s_rz += 0.0;
          } else {
            const double d = diag_p[i] * g_scale;
            const double id = (d > 0.0 && std::isfinite(d)) ? (1.0 / d) : 0.0;
            const double ri = b_p[i];
            const double zi = id * ri;
            inv_d_p[i] = id;
            r_p[i] = ri;
            z_p[i] = zi;
            p_p[i] = zi;
            s_rr += ri * ri;
            s_rz += ri * zi;
          }
        }
        c1_p[ch] = s_rr;
        c2_p[ch] = s_rz;
      }

#ifdef _OPENMP
#pragma omp single
#endif
      {
        double rr0 = 0.0;
        double rz0 = 0.0;
        for (int ch = 0; ch < n_chunks; ++ch) rr0 += c1_p[ch];
        for (int ch = 0; ch < n_chunks; ++ch) rz0 += c2_p[ch];
        b_norm = std::sqrt(rr0);
        rz_old = rz0;
      }

      for (int it = 1; it <= max_iter; ++it) {
        // Sweep 1: Fused SpMV + pAp chunked dot
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int ch = 0; ch < n_chunks; ++ch) {
          const int i0 = ch * DOT_CHUNK;
          const int i1 = i0 + std::min(n - i0, DOT_CHUNK);
          double s_pAp = 0.0;
          for (int u = i0; u < i1; ++u) {
            if (u == ground_idx) {
              Ap_p[u] = 0.0;
              s_pAp += p_p[u] * 0.0;
              continue;
            }
            double acc = (diag_p[u] * g_scale) * p_p[u];
            const size_t p0 = row_ptr_p[u];
            const size_t p1 = row_ptr_p[u + 1];
            for (size_t e = p0; e < p1; ++e) {
              const int v = col_idx_p[e];
              if (v != ground_idx) {
                acc -= (edge_g_p[e] * g_scale) * p_p[v];
              }
            }
            Ap_p[u] = acc;
            s_pAp += p_p[u] * acc;
          }
          c1_p[ch] = s_pAp;
        }

#ifdef _OPENMP
#pragma omp single
#endif
        {
          double pAp = 0.0;
          for (int ch = 0; ch < n_chunks; ++ch) pAp += c1_p[ch];
          if (!std::isfinite(pAp) || pAp <= 0.0) {
            final_it = it;
            stop_flag = true;
          } else {
            alpha = rz_old / pAp;
            if (!std::isfinite(alpha)) {
              final_it = it;
              stop_flag = true;
            }
          }
        }
        if (stop_flag) break;

        // Sweep 2: Fused V_sc/r/z update + rr & rz_new chunked dots
        if (it % 200 != 0) {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
          for (int ch = 0; ch < n_chunks; ++ch) {
            const int i0 = ch * DOT_CHUNK;
            const int i1 = i0 + std::min(n - i0, DOT_CHUNK);
            double s_rr = 0.0;
            double s_rz = 0.0;
            for (int i = i0; i < i1; ++i) {
              if (i != ground_idx) {
                V_sc_p[i] += alpha * p_p[i];
                const double ri = r_p[i] - alpha * Ap_p[i];
                r_p[i] = ri;
                const double zi = inv_d_p[i] * ri;
                z_p[i] = zi;
                s_rr += ri * ri;
                s_rz += ri * zi;
              } else {
                s_rr += r_p[i] * r_p[i];
                s_rz += r_p[i] * z_p[i];
              }
            }
            c1_p[ch] = s_rr;
            c2_p[ch] = s_rz;
          }
        } else {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
          for (int i = 0; i < n; ++i) {
            if (i != ground_idx) V_sc_p[i] += alpha * p_p[i];
          }
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
          for (int ch = 0; ch < n_chunks; ++ch) {
            const int i0 = ch * DOT_CHUNK;
            const int i1 = i0 + std::min(n - i0, DOT_CHUNK);
            double s_rr = 0.0;
            double s_rz = 0.0;
            for (int u = i0; u < i1; ++u) {
              if (u == ground_idx) {
                r_p[u] = 0.0;
                s_rr += 0.0;
                s_rz += 0.0;
                continue;
              }
              double acc = (diag_p[u] * g_scale) * V_sc_p[u];
              const size_t p0 = row_ptr_p[u];
              const size_t p1 = row_ptr_p[u + 1];
              for (size_t e = p0; e < p1; ++e) {
                const int v = col_idx_p[e];
                if (v != ground_idx) {
                  acc -= (edge_g_p[e] * g_scale) * V_sc_p[v];
                }
              }
              const double ri = b_p[u] - acc;
              r_p[u] = ri;
              const double zi = inv_d_p[u] * ri;
              z_p[u] = zi;
              s_rr += ri * ri;
              s_rz += ri * zi;
            }
            c1_p[ch] = s_rr;
            c2_p[ch] = s_rz;
          }
        }

#ifdef _OPENMP
#pragma omp single
#endif
        {
          double rr = 0.0;
          for (int ch = 0; ch < n_chunks; ++ch) rr += c1_p[ch];
          if (!std::isfinite(rr)) {
            final_it = it;
            stop_flag = true;
          } else {
            const double rel_l2 = (b_norm > 0.0) ? (std::sqrt(std::max(0.0, rr)) / b_norm) : 0.0;
            if (rel_l2 <= tol) {
              kirch = compute_kirchhoff_residual(G, V_sc_p, g_scale, b_p, ground_idx, total_inj, b_inf);
              if (std::isfinite(kirch) && (kirch <= tol || kirch <= kirch_eps_floor)) {
                conv = true;
                final_it = it;
                stop_flag = true;
              }
            }
            if (!stop_flag) {
              double rz_new = 0.0;
              for (int ch = 0; ch < n_chunks; ++ch) rz_new += c2_p[ch];
              if (!std::isfinite(rz_new) || rz_old == 0.0) {
                final_it = it;
                stop_flag = true;
              } else {
                beta = rz_new / rz_old;
                if (!std::isfinite(beta)) {
                  final_it = it;
                  stop_flag = true;
                } else {
                  rz_old = rz_new;
                }
              }
            }
          }
        }
        if (stop_flag) break;

        // Sweep 3: p = z + beta * p
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int i = 0; i < n; ++i) {
          if (i != ground_idx) {
            p_p[i] = z_p[i] + beta * p_p[i];
          }
        }
      }
    }
  }

  if (!conv) {
    kirch = compute_kirchhoff_residual(G, V_sc_p, g_scale, b_p, ground_idx, total_inj, b_inf);
    if (std::isfinite(kirch) && (kirch <= tol || kirch <= kirch_eps_floor)) conv = true;
  }
  double* V_p = V.data();
  for (int i = 0; i < n; ++i) {
    V_p[i] = std::ldexp(V_sc_p[i], g_shift);
  }
  if (V_scaled_out) {
    V_scaled_out->resize(static_cast<size_t>(n));
    std::copy(V_sc_p, V_sc_p + n, V_scaled_out->data());
  }
  res.iterations = std::min(final_it, max_iter);
  res.converged = conv;
  res.kirchhoff_resid = kirch;
  return res;
}

// Compute Circuitscape node current density: 0.5 * (sum_{v~u} g_uv |V_u - V_v| + |I_ext_u|)
// Evaluated on scaled pair (g_scale * g_uv, V_scaled) to prevent 0 * Inf = NaN at extreme scales.
static inline void compute_node_current(const CSRGraph& G,
                                        const std::vector<double>& V_scaled,
                                        double g_scale,
                                        const std::vector<double>& b,
                                        int ground_idx,
                                        double total_inj,
                                        std::vector<double>& node_curr) {
  const int n = G.n;
  node_curr.resize(static_cast<size_t>(n));
  for (int u = 0; u < n; ++u) {
    const double vu = V_scaled[static_cast<size_t>(u)];
    double sum_abs = 0.0;
    const size_t p0 = G.row_ptr[static_cast<size_t>(u)];
    const size_t p1 = G.row_ptr[static_cast<size_t>(u + 1)];
    for (size_t e = p0; e < p1; ++e) {
      const int v = G.col_idx[static_cast<size_t>(e)];
      sum_abs += (G.edge_g[static_cast<size_t>(e)] * g_scale) * std::fabs(vu - V_scaled[static_cast<size_t>(v)]);
    }
    const double i_ext = (u == ground_idx) ? std::fabs(total_inj) : std::fabs(b[static_cast<size_t>(u)]);
    node_curr[static_cast<size_t>(u)] = 0.5 * (sum_abs + i_ext);
  }
}

static inline double edge_dist_m(int r1, int c1, int r2, int c2,
                                 const double* dx_row_m, double dy_m) {
  if (r1 == r2) return dx_row_m[r1];
  if (c1 == c2) return dy_m;
  const double dx_mid = 0.5 * (dx_row_m[r1] + dx_row_m[r2]);
  return std::hypot(dx_mid, dy_m);
}

// Build CSR subgraph for a connected component (or whole active graph)
static CSRGraph build_grid_csr(const std::vector<int>& cell_to_local,
                               const std::vector<int>& local_to_cell,
                               const double* res_p,
                               int H, int W,
                               const double* dx_row_m,
                               double dy_m,
                               int directions,
                               bool uniform_res) {
  static const int dr4[4] = {-1, 0, 0, 1};
  static const int dc4[4] = { 0,-1, 1, 0};
  static const int dr8[8] = {-1,-1,-1, 0, 0, 1, 1, 1};
  static const int dc8[8] = {-1, 0, 1,-1, 1,-1, 0, 1};
  const int n_nb = (directions == 4) ? 4 : 8;
  const int* dr = (directions == 4) ? dr4 : dr8;
  const int* dc = (directions == 4) ? dc4 : dc8;

  const int M = static_cast<int>(local_to_cell.size());
  CSRGraph G;
  G.n = M;
  G.row_ptr.assign(static_cast<size_t>(M) + 1, 0);
  G.diag.assign(static_cast<size_t>(M), 0.0);
  G.col_idx.reserve(static_cast<size_t>(M) * static_cast<size_t>(n_nb));
  G.edge_g.reserve(static_cast<size_t>(M) * static_cast<size_t>(n_nb));

  for (int u = 0; u < M; ++u) {
    const int cell = local_to_cell[static_cast<size_t>(u)];
    const int r = cell / W;
    const int c = cell % W;
    const double ru = uniform_res ? 1.0 : res_p[cell];
    double d_acc = 0.0;
    for (int k = 0; k < n_nb; ++k) {
      const int nr = r + dr[k];
      const int nc = c + dc[k];
      if (nr < 0 || nr >= H || nc < 0 || nc >= W) continue;
      const int ncell = nr * W + nc;
      const int v = cell_to_local[static_cast<size_t>(ncell)];
      if (v < 0) continue;
      const double rv = uniform_res ? 1.0 : res_p[ncell];
      const double dist = edge_dist_m(r, c, nr, nc, dx_row_m, dy_m);
      const double g = edge_conductance(ru, rv, dist);
      if (g <= 0.0) continue;
      G.col_idx.push_back(v);
      G.edge_g.push_back(g);
      d_acc += g;
    }
    G.diag[static_cast<size_t>(u)] = d_acc;
    G.row_ptr[static_cast<size_t>(u + 1)] = G.col_idx.size();
  }
  return G;
}

#include "circuit_superposition.h"

} // namespace fb_circ

// -----------------------------------------------------------------------------
// 1. Pure-C++17 OpenMP Dirichlet-Grounded Jacobi-PCG Circuit Theory Engine
// -----------------------------------------------------------------------------
// Check the same capacity bound before R materialises raster values.
// [[Rcpp::export(rng = false)]]
double circuit_edge_capacity_cpp(int rows, int columns, int directions) {
  const size_t cells = fb_circ::checked_grid_cells(rows, columns, directions);
  return static_cast<double>(cells * static_cast<size_t>(directions));
}

// [[Rcpp::export(rng = false)]]
List circuit_solve_cpp(NumericVector res_grid,
                       int H, int W,
                       NumericVector dx_row_m,
                       double dy_m,
                       int directions,
                       IntegerVector src_cells_1based,
                       IntegerVector dst_cells_1based,
                       bool pairwise_mode,
                       double tol = 1e-8,
                       int max_iter = 10000,
                       int max_solves = 50000,
                       int n_threads = 1,
                       bool superposition = false) {
  const size_t N = fb_circ::checked_grid_cells(H, W, directions);
  if (static_cast<size_t>(res_grid.size()) != N) stop("`res_grid` length must equal H * W.");
  if (dx_row_m.size() != H) stop("`dx_row_m` length must equal H.");
  if (!std::isfinite(tol) || tol <= 0.0) stop("`tol` must be positive and finite.");
  if (max_iter < 1) stop("`max_iter` must be >= 1.");

  const double* res_p = REAL(res_grid);
  const double* dx_p  = REAL(dx_row_m);
  int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif

  // Identify valid passable cells (finite and > 0)
  std::vector<int> cell_to_active(N, -1);
  std::vector<int> active_to_cell;
  active_to_cell.reserve(N);
  for (size_t i = 0; i < N; ++i) {
    if (std::isfinite(res_p[i]) && res_p[i] > 0.0) {
      cell_to_active[i] = static_cast<int>(active_to_cell.size());
      active_to_cell.push_back(static_cast<int>(i));
    }
  }
  const int n_act = static_cast<int>(active_to_cell.size());
  if (n_act == 0) stop("No valid finite positive resistance cells found in `resistance`.");

  // Validate ALL sources and targets lie on passable cells (report impassable endpoints)
  if (src_cells_1based.size() > std::numeric_limits<int>::max() ||
      dst_cells_1based.size() > std::numeric_limits<int>::max()) {
    stop("Circuit terminal count exceeds the signed integer index limit.");
  }
  const int ns = static_cast<int>(src_cells_1based.size());
  const int nd = static_cast<int>(dst_cells_1based.size());
  std::vector<int> s_cells(static_cast<size_t>(ns));
  for (int i = 0; i < ns; ++i) {
    if (src_cells_1based[i] < 1) stop("Source cell indices must be positive and non-missing.");
    const int c0 = src_cells_1based[i] - 1;
    if (c0 < 0 || static_cast<size_t>(c0) >= N || cell_to_active[static_cast<size_t>(c0)] < 0) {
      stop("Source cell %d falls on an NA or impassable barrier cell (resistance <= 0 or NA).", src_cells_1based[i]);
    }
    s_cells[static_cast<size_t>(i)] = c0;
  }
  std::vector<int> d_cells(static_cast<size_t>(nd));
  for (int i = 0; i < nd; ++i) {
    if (dst_cells_1based[i] < 1) stop("Target cell indices must be positive and non-missing.");
    const int c0 = dst_cells_1based[i] - 1;
    if (c0 < 0 || static_cast<size_t>(c0) >= N || cell_to_active[static_cast<size_t>(c0)] < 0) {
      stop("Target cell %d falls on an NA or impassable barrier cell (resistance <= 0 or NA).", dst_cells_1based[i]);
    }
    d_cells[static_cast<size_t>(i)] = c0;
  }

  // Union-Find connected components across active cells
  std::vector<int> parent(static_cast<size_t>(n_act));
  std::vector<int> rnk(static_cast<size_t>(n_act), 0);
  for (int i = 0; i < n_act; ++i) parent[static_cast<size_t>(i)] = i;
  auto find_rt = [&](int x) {
    while (parent[static_cast<size_t>(x)] != x) {
      int p = parent[static_cast<size_t>(x)];
      parent[static_cast<size_t>(x)] = parent[static_cast<size_t>(p)];
      x = p;
    }
    return x;
  };
  auto unite = [&](int a, int b) {
    int ra = find_rt(a), rb = find_rt(b);
    if (ra == rb) return;
    if (rnk[static_cast<size_t>(ra)] < rnk[static_cast<size_t>(rb)]) std::swap(ra, rb);
    parent[static_cast<size_t>(rb)] = ra;
    if (rnk[static_cast<size_t>(ra)] == rnk[static_cast<size_t>(rb)]) rnk[static_cast<size_t>(ra)]++;
  };

  for (int r = 0; r < H; ++r) {
    const size_t ro = static_cast<size_t>(r) * static_cast<size_t>(W);
    for (int c = 0; c < W; ++c) {
      const size_t uc = ro + static_cast<size_t>(c);
      const int u = cell_to_active[uc];
      if (u < 0) continue;
      const double ru = res_p[uc];
      if (c > 0) {
        const size_t vc = uc - 1;
        int v = cell_to_active[vc];
        if (v >= 0 && fb_circ::edge_conductance(ru, res_p[vc], dx_p[r]) > 0.0) unite(u, v);
      }
      if (r > 0) {
        const size_t up = ro - static_cast<size_t>(W) + static_cast<size_t>(c);
        int v = cell_to_active[up];
        if (v >= 0 && fb_circ::edge_conductance(ru, res_p[up], dy_m) > 0.0) unite(u, v);
        if (directions == 8) {
          const double diag_d = fb_circ::edge_dist_m(r, c, r - 1, c - 1, dx_p, dy_m);
          if (c > 0) {
            int vl = cell_to_active[up - 1];
            if (vl >= 0 && fb_circ::edge_conductance(ru, res_p[up - 1], diag_d) > 0.0) unite(u, vl);
          }
          if (c + 1 < W) {
            int vr = cell_to_active[up + 1];
            if (vr >= 0 && fb_circ::edge_conductance(ru, res_p[up + 1], diag_d) > 0.0) unite(u, vr);
          }
        }
      }
    }
  }

  std::vector<int> root_to_cid(static_cast<size_t>(n_act), -1);
  std::vector<int> comp_id(static_cast<size_t>(n_act), -1);
  int n_components = 0;
  for (int i = 0; i < n_act; ++i) {
    int rt = find_rt(i);
    if (root_to_cid[static_cast<size_t>(rt)] < 0) {
      root_to_cid[static_cast<size_t>(rt)] = n_components++;
    }
    comp_id[static_cast<size_t>(i)] = root_to_cid[static_cast<size_t>(rt)];
  }

  // Group cells per component (lazy CSR build only for components that receive solves)
  std::vector<std::vector<int>> comp_cells(static_cast<size_t>(n_components));
  for (int i = 0; i < n_act; ++i) {
    comp_cells[static_cast<size_t>(comp_id[static_cast<size_t>(i)])].push_back(active_to_cell[static_cast<size_t>(i)]);
  }
  std::vector<bool> comp_built(static_cast<size_t>(n_components), false);
  std::vector<fb_circ::CSRGraph> comp_graphs(static_cast<size_t>(n_components));
  std::vector<int> cell_to_local(N, -1);

  auto ensure_comp_graph = [&](int cid) {
    if (comp_built[static_cast<size_t>(cid)]) return;
    const auto& clist = comp_cells[static_cast<size_t>(cid)];
    for (size_t k = 0; k < clist.size(); ++k) {
      cell_to_local[static_cast<size_t>(clist[k])] = static_cast<int>(k);
    }
    comp_graphs[static_cast<size_t>(cid)] = fb_circ::build_grid_csr(
      cell_to_local, clist, res_p, H, W, dx_p, dy_m, directions, false
    );
    comp_built[static_cast<size_t>(cid)] = true;
  };

  // Build ordered pair list
  struct PairSpec { int row_i; int col_j; int s_cell; int t_cell; };
  std::vector<PairSpec> pairs;
  int mat_nrow = pairwise_mode ? ns : ns;
  int mat_ncol = pairwise_mode ? ns : nd;

  if (pairwise_mode) {
    if (ns < 2) stop("Pairwise circuit mode (`targets = NULL`) requires at least 2 distinct source cells.");
    const long long np = static_cast<long long>(ns) * static_cast<long long>(ns - 1) / 2LL;
    if (np > static_cast<long long>(max_solves)) {
      stop("Requested %lld pairwise circuit solves exceeds `max_solves` (%d).", np, max_solves);
    }
    pairs.reserve(static_cast<size_t>(np));
    for (int i = 0; i < ns; ++i) {
      for (int j = i + 1; j < ns; ++j) {
        pairs.push_back(PairSpec{i, j, s_cells[static_cast<size_t>(i)], s_cells[static_cast<size_t>(j)]});
      }
    }
  } else {
    if (ns < 1 || nd < 1) stop("Source-to-target circuit mode requires at least 1 source and 1 target cell.");
    const long long np = static_cast<long long>(ns) * static_cast<long long>(nd);
    if (np > static_cast<long long>(max_solves)) {
      stop("Requested %lld source-target circuit solves exceeds `max_solves` (%d).", np, max_solves);
    }
    pairs.reserve(static_cast<size_t>(np));
    for (int i = 0; i < ns; ++i) {
      for (int j = 0; j < nd; ++j) {
        pairs.push_back(PairSpec{i, j, s_cells[static_cast<size_t>(i)], d_cells[static_cast<size_t>(j)]});
      }
    }
  }

  NumericMatrix r_eff_mat(mat_nrow, mat_ncol);
  std::fill(r_eff_mat.begin(), r_eff_mat.end(), 0.0);

  std::vector<double> cum_current(N, NA_REAL);
  for (int i = 0; i < n_act; ++i) cum_current[static_cast<size_t>(active_to_cell[static_cast<size_t>(i)])] = 0.0;

  const int n_pairs = static_cast<int>(pairs.size());
  IntegerVector diag_src(n_pairs), diag_dst(n_pairs), diag_iter(n_pairs);
  LogicalVector diag_same(n_pairs), diag_conv(n_pairs);
  NumericVector diag_reff(n_pairs), diag_kirch(n_pairs), diag_tol(n_pairs, tol);

  std::vector<double> V_buf, V_sc_buf, b_buf, curr_buf;
  fb_circ::PCGWorkspace pcg_ws;

  std::vector<bool> used_superposition(static_cast<size_t>(n_components), false);
  int n_linear_solves = 0;
  int n_high_contrast = 0;
  int n_other_fallback = 0;
  if (superposition) {
    std::vector<std::vector<int>> component_sources(n_components), component_targets(n_components);
    std::vector<std::vector<int>> component_pairs(n_components);
    for (int cell : s_cells) component_sources[comp_id[cell_to_active[cell]]].push_back(cell);
    if (!pairwise_mode) {
      for (int cell : d_cells) component_targets[comp_id[cell_to_active[cell]]].push_back(cell);
    }
    for (int k = 0; k < n_pairs; ++k) {
      const PairSpec& pair = pairs[k];
      const int component = comp_id[cell_to_active[pair.s_cell]];
      if (pair.s_cell != pair.t_cell && component == comp_id[cell_to_active[pair.t_cell]]) {
        component_pairs[component].push_back(k);
      }
    }
    for (int component = 0; component < n_components; ++component) {
      if (component_pairs[component].empty()) continue;
      const auto& cells = comp_cells[component];
      double min_resistance = std::numeric_limits<double>::infinity();
      double max_resistance = 0.0;
      for (int cell : cells) {
        min_resistance = std::min(min_resistance, res_p[cell]);
        max_resistance = std::max(max_resistance, res_p[cell]);
      }
      if (max_resistance / min_resistance >= 1e9) {
        ++n_high_contrast;
        continue;
      }
      ensure_comp_graph(component);
      const auto& graph = comp_graphs[component];
      const auto& sources = component_sources[component];
      const auto& targets = component_targets[component];
      fb_circ::CircuitBasis basis;
      for (int cell : sources) basis.terminals.push_back(cell_to_local[cell]);
      for (int cell : targets) basis.terminals.push_back(cell_to_local[cell]);
      std::sort(basis.terminals.begin(), basis.terminals.end());
      basis.terminals.erase(std::unique(basis.terminals.begin(), basis.terminals.end()), basis.terminals.end());
      // Bound the dense voltage cache and per-worker CG vectors. Only one
      // component owns this allocation at a time.
      const size_t bytes_per_cell = sizeof(fb_circ::DoubleDouble) * basis.terminals.size() +
        4ULL * sizeof(double) * std::min(static_cast<size_t>(nt), basis.terminals.size() - 1);
      constexpr size_t cache_budget = 512ULL * 1024 * 1024;
      if (static_cast<size_t>(graph.n) > cache_budget / bytes_per_cell) {
        ++n_other_fallback;
        continue;
      }
      const bool ready = fb_circ::build_circuit_basis(graph, basis, tol, max_iter, nt);
      n_linear_solves += static_cast<int>(basis.voltage.empty() ? 0 : basis.terminals.size() - 1);
      if (!ready) {
        ++n_other_fallback;
        continue;
      }
      bool valid = true;
      for (int k : component_pairs[component]) {
        const PairSpec& pair = pairs[k];
        const int s = cell_to_local[pair.s_cell], t = cell_to_local[pair.t_cell];
        const int source = basis.index(s), target = basis.index(t);
        const fb_circ::DoubleDouble* from_source = basis.at(source, graph.n);
        const fb_circ::DoubleDouble* from_target = basis.at(target, graph.n);
        const fb_circ::DoubleDouble diff_sum =
          (from_source[s] - from_source[t]) + (from_target[t] - from_target[s]);
        const double resistance = basis.scale * diff_sum.to_double();
        if (!std::isfinite(resistance) || resistance <= 0.0) {
          valid = false;
          break;
        }
        r_eff_mat(pair.row_i, pair.col_j) = resistance;
        if (pairwise_mode) r_eff_mat(pair.col_j, pair.row_i) = resistance;
        diag_src[k] = pair.s_cell + 1;
        diag_dst[k] = pair.t_cell + 1;
        diag_same[k] = true;
        diag_reff[k] = resistance;
        diag_iter[k] = std::max(basis.iterations[source], basis.iterations[target]);
        diag_conv[k] = true;
        // The triangle inequality gives an upper bound on the pair residual.
        diag_kirch[k] = basis.residual[source] + basis.residual[target];
      }
      if (!valid) {
        ++n_other_fallback;
        continue;
      }
      std::vector<int> source_index, target_index;
      for (int cell : sources) source_index.push_back(basis.index(cell_to_local[cell]));
      for (int cell : targets) target_index.push_back(basis.index(cell_to_local[cell]));
      fb_circ::sum_superposed_currents(graph, basis, source_index, target_index, pairwise_mode, curr_buf);
      for (int u = 0; u < graph.n; ++u) cum_current[cells[u]] = curr_buf[u];
      used_superposition[component] = true;
    }
  }

  for (int k = 0; k < n_pairs; ++k) {
    const PairSpec& ps = pairs[static_cast<size_t>(k)];
    diag_src[k] = ps.s_cell + 1;
    diag_dst[k] = ps.t_cell + 1;

    if (ps.s_cell == ps.t_cell) {
      r_eff_mat(ps.row_i, ps.col_j) = 0.0;
      if (pairwise_mode) r_eff_mat(ps.col_j, ps.row_i) = 0.0;
      diag_same[k]  = true;
      diag_reff[k]  = 0.0;
      diag_iter[k]  = 0;
      diag_conv[k]  = true;
      diag_kirch[k] = 0.0;
      continue;
    }

    const int cid_s = comp_id[static_cast<size_t>(cell_to_active[static_cast<size_t>(ps.s_cell)])];
    const int cid_t = comp_id[static_cast<size_t>(cell_to_active[static_cast<size_t>(ps.t_cell)])];
    if (cid_s != cid_t) {
      r_eff_mat(ps.row_i, ps.col_j) = R_PosInf;
      if (pairwise_mode) r_eff_mat(ps.col_j, ps.row_i) = R_PosInf;
      diag_same[k]  = false;
      diag_reff[k]  = R_PosInf;
      diag_iter[k]  = 0;
      diag_conv[k]  = true;
      diag_kirch[k] = 0.0;
      continue;
    }

    if (used_superposition[cid_s]) continue;
    ++n_linear_solves;
    ensure_comp_graph(cid_s);
    const fb_circ::CSRGraph& G = comp_graphs[static_cast<size_t>(cid_s)];
    const auto& clist = comp_cells[static_cast<size_t>(cid_s)];
    const int s_loc = cell_to_local[static_cast<size_t>(ps.s_cell)];
    const int t_loc = cell_to_local[static_cast<size_t>(ps.t_cell)];

    b_buf.assign(static_cast<size_t>(G.n), 0.0);
    b_buf[static_cast<size_t>(s_loc)] = 1.0;

    fb_circ::PCGResult pres = fb_circ::solve_jacobi_pcg(G, b_buf, t_loc, tol, max_iter, nt, V_buf, &V_sc_buf, &pcg_ws);
    double reff = V_buf[static_cast<size_t>(s_loc)];
    if (!std::isfinite(reff)) {
      if (std::isinf(reff) && reff > 0.0) {
        reff = R_PosInf;
      } else {
        reff = NA_REAL;
        pres.converged = false;
      }
    } else if (reff <= 0.0) {
      // Distinct connected cells must never report R_eff <= 0 (overflow/singular breakdown guard)
      reff = NA_REAL;
      pres.converged = false;
    }

    r_eff_mat(ps.row_i, ps.col_j) = reff;
    if (pairwise_mode) r_eff_mat(ps.col_j, ps.row_i) = reff;

    fb_circ::compute_node_current(G, V_sc_buf, pres.g_scale, b_buf, t_loc, 1.0, curr_buf);
    for (int u = 0; u < G.n; ++u) {
      cum_current[static_cast<size_t>(clist[static_cast<size_t>(u)])] += curr_buf[static_cast<size_t>(u)];
    }

    diag_same[k]  = true;
    diag_reff[k]  = reff;
    diag_iter[k]  = pres.iterations;
    diag_conv[k]  = pres.converged;
    diag_kirch[k] = pres.kirchhoff_resid;
  }

  NumericVector current_out(static_cast<R_xlen_t>(N));
  for (size_t i = 0; i < N; ++i) current_out[static_cast<R_xlen_t>(i)] = cum_current[i];

  DataFrame diag_df = DataFrame::create(
    _["src_cell"]           = diag_src,
    _["dst_cell"]           = diag_dst,
    _["same_component"]     = diag_same,
    _["r_eff"]              = diag_reff,
    _["iterations"]         = diag_iter,
    _["converged"]          = diag_conv,
    _["kirchhoff_residual"] = diag_kirch,
    _["tol"]                = diag_tol,
    _["stringsAsFactors"]   = false
  );

  fc::NamedResult result(List::create(
    _["effective_resistance"] = r_eff_mat,
    _["current"]              = current_out,
    _["n_components"]         = n_components,
    _["diagnostics"]          = diag_df
  ), superposition ? 4 : 0);
  if (superposition) {
    result.add("n_linear_solves", n_linear_solves);
    result.add("n_high_contrast_fallback", n_high_contrast);
    result.add("n_other_fallback", n_other_fallback);
    result.add("residual_upper_bound", true);
  }
  return result.finish();
}

// -----------------------------------------------------------------------------
// 2. Pure-C++17 OpenMP Exact Omniscape.jl-Polarity Moving-Window Engine
//    (Ground target pixel/block, inject from circular-window sources,
//     fixed-order deterministic batch reduction -> 1T == 2T == 4T; Audit G3/G7)
// -----------------------------------------------------------------------------
// [[Rcpp::export(rng = false)]]
List omniscape_cpp(NumericVector res_grid,
                   NumericVector src_grid,
                   int H, int W,
                   NumericVector dx_row_m,
                   double dy_m,
                   int directions,
                   int radius_cells,
                   int block_size,
                   double source_threshold,
                   double tol = 1e-8,
                   int max_iter = 10000,
                   bool compute_null = false,
                   int max_solves = 50000,
                   int n_threads = 1) {
  const size_t N = fb_circ::checked_grid_cells(H, W, directions);
  if (static_cast<size_t>(res_grid.size()) != N) stop("`res_grid` length must equal H * W.");
  if (static_cast<size_t>(src_grid.size()) != N) stop("`src_grid` length must equal H * W.");
  if (dx_row_m.size() != H) stop("`dx_row_m` length must equal H.");
  if (radius_cells < 1) stop("`radius_cells` must be a positive integer >= 1.");
  if (block_size < 1 || (block_size % 2 == 0)) {
    stop("`block_size` must be a positive odd integer (Omniscape.jl requirement).");
  }
  if (!std::isfinite(tol) || tol <= 0.0) stop("`tol` must be positive and finite.");
  if (max_iter < 1) stop("`max_iter` must be >= 1.");

  const double* res_p = REAL(res_grid);
  const double* src_p = REAL(src_grid);
  const double* dx_p  = REAL(dx_row_m);
  int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif

  std::vector<uint8_t> passable(N, 0);
  for (size_t i = 0; i < N; ++i) {
    if (std::isfinite(res_p[i]) && res_p[i] > 0.0) passable[i] = 1;
  }

  struct TargetSpec {
    int tr, tc;
    int r0, r1, c0, c1;
    double target_strength;
  };
  std::vector<TargetSpec> targets;
  const int64_t half_b = (block_size - 1) / 2;

  for (int64_t br = half_b; br < H; br += block_size) {
    const int r0 = static_cast<int>(br - half_b);
    const int r1 = static_cast<int>(std::min<int64_t>(H - 1, br + half_b));
    for (int64_t bc = half_b; bc < W; bc += block_size) {
      const int c0 = static_cast<int>(bc - half_b);
      const int c1 = static_cast<int>(std::min<int64_t>(W - 1, bc + half_b));
      double t_str = 0.0;
      int best_r = -1, best_c = -1;
      int64_t best_d2 = std::numeric_limits<int64_t>::max();
      for (int r = r0; r <= r1; ++r) {
        for (int c = c0; c <= c1; ++c) {
          const size_t idx = static_cast<size_t>(r) * static_cast<size_t>(W) + static_cast<size_t>(c);
          if (!passable[idx]) continue;
          const double sv = src_p[idx];
          if (std::isfinite(sv) && sv > source_threshold && sv > 0.0) {
            t_str += sv;
          }
          const int64_t row_offset = r - br;
          const int64_t col_offset = c - bc;
          const int64_t d2 = row_offset * row_offset + col_offset * col_offset;
          if (d2 < best_d2) {
            best_d2 = d2;
            best_r = r;
            best_c = c;
          }
        }
      }
      if (best_r >= 0 && t_str > 0.0) {
        targets.push_back(TargetSpec{best_r, best_c, r0, r1, c0, c1, t_str});
      }
    }
  }

  const int n_targets = static_cast<int>(targets.size());
  const long long planned_solves = static_cast<long long>(n_targets) * (compute_null ? 2LL : 1LL);
  if (planned_solves > static_cast<long long>(max_solves)) {
    stop("Omniscape would require %lld target solves, exceeding `max_solves` (%d). Increase `block_size` (odd integer) or raise `max_solves`.",
         planned_solves, max_solves);
  }

  static const int dr4[4] = {-1, 0, 0, 1};
  static const int dc4[4] = { 0,-1, 1, 0};
  static const int dr8[8] = {-1,-1,-1, 0, 0, 1, 1, 1};
  static const int dc8[8] = {-1, 0, 1,-1, 1,-1, 0, 1};
  const int n_nb = (directions == 4) ? 4 : 8;
  const int* dr = (directions == 4) ? dr4 : dr8;
  const int* dc = (directions == 4) ? dc4 : dc8;
  const int64_t radius = radius_cells;
  const int64_t r2_lim = radius * radius;

  struct PassStats {
    int n_solves = 0;
    int n_nonconverged = 0;
    bool all_converged = true;
    double max_kirch = 0.0;
    int max_iters = 0;
  };

  // Precompute per-row diagonal distances once (O(H) hypot calls instead of O(n_targets * r^2))
  std::vector<double> diag_dn_m(static_cast<size_t>(H), 0.0);
  for (int r = 0; r + 1 < H; ++r) {
    diag_dn_m[static_cast<size_t>(r)] = fb_circ::edge_dist_m(r, 0, r + 1, 1, dx_p, dy_m);
  }

  // Per-thread reusable workspace: zero per-window heap allocations inside Omniscape loop
  struct OmniscapeWorkspace {
    std::vector<int> box_to_loc;
    std::vector<int> loc_to_cell;
    std::vector<int> bfs_q;
    std::vector<double> b_vec;
    fb_circ::CSRGraph Gloc;
    std::vector<double> V_loc;
    std::vector<double> V_sc_loc;
    std::vector<double> curr_loc;
    fb_circ::PCGWorkspace pcg_ws;

    void reserve_window(size_t est_cells, int n_nb_in) {
      box_to_loc.resize(est_cells, -1);
      loc_to_cell.reserve(est_cells);
      bfs_q.resize(est_cells);
      b_vec.reserve(est_cells);
      Gloc.row_ptr.reserve(est_cells + 1ULL);
      Gloc.diag.reserve(est_cells);
      Gloc.col_idx.reserve(est_cells * static_cast<size_t>(n_nb_in));
      Gloc.edge_g.reserve(est_cells * static_cast<size_t>(n_nb_in));
      V_loc.reserve(est_cells);
      V_sc_loc.reserve(est_cells);
      curr_loc.reserve(est_cells);
      const int max_chunks = 1 + (static_cast<int>(est_cells) - 1) / fb_circ::DOT_CHUNK;
      pcg_ws.ensure_size(static_cast<int>(est_cells), max_chunks);
    }
  };

  const int64_t max_win_h = std::min<int64_t>(H, 2 * radius + 1);
  const int64_t max_win_w = std::min<int64_t>(W, 2 * radius + 1);
  const size_t est_win_cells = static_cast<size_t>(max_win_h * max_win_w);
  const int nt_eff = (nt > 1 && n_targets > 1) ? nt : 1;
  std::vector<OmniscapeWorkspace> workspaces(static_cast<size_t>(nt_eff));
  if (n_targets > 0) {
    for (int t = 0; t < nt_eff; ++t) {
      workspaces[static_cast<size_t>(t)].reserve_window(est_win_cells, n_nb);
    }
  }

  auto run_pass = [&](bool uniform_res, std::vector<double>& out_curr) -> PassStats {
    out_curr.assign(N, NA_REAL);
    for (size_t i = 0; i < N; ++i) if (passable[i]) out_curr[i] = 0.0;

    PassStats ps;
    if (n_targets == 0) return ps;

    // Precompute global undirected grid edge conductances when <= 64 MB
    // (half-edges per cell: 0=E(0,+1), 1=S(+1,0), 2=SE(+1,+1), 3=SW(+1,-1); symmetric -> 0.0 ULP exact).
    const size_t n_half = (directions == 4) ? 2ULL : 4ULL;
    const bool use_global_g = (N <= (64ULL * 1024ULL * 1024ULL) / (n_half * sizeof(double)));
    std::vector<double> g_global;
    if (use_global_g) {
      g_global.assign(N * n_half, 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt_eff) if(nt_eff > 1 && H >= 16)
#endif
      for (int r = 0; r < H; ++r) {
        const size_t ro = static_cast<size_t>(r) * static_cast<size_t>(W);
        const double dx_r = dx_p[r];
        const double dd_r = (r + 1 < H) ? diag_dn_m[static_cast<size_t>(r)] : 0.0;
        for (int c = 0; c < W; ++c) {
          const size_t u = ro + static_cast<size_t>(c);
          if (!passable[u]) continue;
          const double ru = uniform_res ? 1.0 : res_p[u];
          const size_t base = u * n_half;
          if (c + 1 < W) {
            const size_t v = u + 1ULL;
            if (passable[v]) {
              const double rv = uniform_res ? 1.0 : res_p[v];
              g_global[base] = fb_circ::edge_conductance(ru, rv, dx_r);
            }
          }
          if (r + 1 < H) {
            const size_t vs = u + static_cast<size_t>(W);
            if (passable[vs]) {
              const double rv = uniform_res ? 1.0 : res_p[vs];
              g_global[base + 1ULL] = fb_circ::edge_conductance(ru, rv, dy_m);
            }
            if (directions == 8) {
              if (c + 1 < W) {
                const size_t vse = vs + 1ULL;
                if (passable[vse]) {
                  const double rv = uniform_res ? 1.0 : res_p[vse];
                  g_global[base + 2ULL] = fb_circ::edge_conductance(ru, rv, dd_r);
                }
              }
              if (c > 0) {
                const size_t vsw = vs - 1ULL;
                if (passable[vsw]) {
                  const double rv = uniform_res ? 1.0 : res_p[vsw];
                  g_global[base + 3ULL] = fb_circ::edge_conductance(ru, rv, dd_r);
                }
              }
            }
          }
        }
      }
    }
    const double* g_glob_p = use_global_g ? g_global.data() : nullptr;

    auto get_edge_g = [&](int gr, int gc, int ngr, int ngc, double ru) noexcept -> double {
      if (g_glob_p) {
        const int ddr = ngr - gr;
        const int ddc = ngc - gc;
        if (ddr == 0) {
          const size_t u0 = static_cast<size_t>(gr) * static_cast<size_t>(W) + static_cast<size_t>(ddc > 0 ? gc : ngc);
          return g_glob_p[u0 * n_half];
        } else if (ddc == 0) {
          const size_t u0 = static_cast<size_t>(ddr > 0 ? gr : ngr) * static_cast<size_t>(W) + static_cast<size_t>(gc);
          return g_glob_p[u0 * n_half + 1ULL];
        } else if (ddr == ddc) {
          const size_t u0 = static_cast<size_t>(ddr > 0 ? gr : ngr) * static_cast<size_t>(W) + static_cast<size_t>(ddr > 0 ? gc : ngc);
          return g_glob_p[u0 * n_half + 2ULL];
        } else {
          const size_t u0 = static_cast<size_t>(ddr > 0 ? gr : ngr) * static_cast<size_t>(W) + static_cast<size_t>(ddr > 0 ? gc : ngc);
          return g_glob_p[u0 * n_half + 3ULL];
        }
      }
      const size_t gcell = static_cast<size_t>(ngr) * static_cast<size_t>(W) + static_cast<size_t>(ngc);
      const double rv = uniform_res ? 1.0 : res_p[gcell];
      const double dist = (gr == ngr) ? dx_p[gr] : ((gc == ngc) ? dy_m : diag_dn_m[static_cast<size_t>(std::min(gr, ngr))]);
      return fb_circ::edge_conductance(ru, rv, dist);
    };

    const int batch_sz = std::max(1, std::min(64, static_cast<int>((32ULL * 1024ULL * 1024ULL) / std::max<size_t>(1, est_win_cells * 16ULL))));

    std::vector<std::vector<std::pair<int, double>>> batch_updates(static_cast<size_t>(batch_sz));
    std::vector<int> b_solved(static_cast<size_t>(batch_sz), 0);
    std::vector<int> b_conv(static_cast<size_t>(batch_sz), 1);
    std::vector<int> b_iters(static_cast<size_t>(batch_sz), 0);
    std::vector<double> b_kirch(static_cast<size_t>(batch_sz), 0.0);

    for (int b0 = 0; b0 < n_targets; b0 += std::min(batch_sz, n_targets - b0)) {
      const int blen = std::min(batch_sz, n_targets - b0);
      fc::OmpExceptionGuard omp_err;

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(nt_eff) if(nt_eff > 1 && blen > 1)
#endif
      for (int k = 0; k < blen; ++k) {
        if (omp_err.has_error()) continue;
        try {
#ifdef _OPENMP
        const int tid = (nt_eff > 1 && blen > 1) ? omp_get_thread_num() : 0;
#else
        const int tid = 0;
#endif
        OmniscapeWorkspace& ws = workspaces[static_cast<size_t>(tid)];
        const TargetSpec& ts = targets[static_cast<size_t>(b0 + k)];
        batch_updates[static_cast<size_t>(k)].clear();
        b_solved[static_cast<size_t>(k)] = 0;
        b_conv[static_cast<size_t>(k)]   = 1;
        b_iters[static_cast<size_t>(k)]  = 0;
        b_kirch[static_cast<size_t>(k)]  = 0.0;

        const int wr0 = static_cast<int>(std::max<int64_t>(0, ts.tr - radius));
        const int wr1 = static_cast<int>(std::min<int64_t>(H - 1, ts.tr + radius));
        const int wc0 = static_cast<int>(std::max<int64_t>(0, ts.tc - radius));
        const int wc1 = static_cast<int>(std::min<int64_t>(W - 1, ts.tc + radius));
        const int wh = wr1 - wr0 + 1;
        const int ww = wc1 - wc0 + 1;
        const int wN = wh * ww;

        // BFS from grounded target (ts.tr, ts.tc) strictly inside circular window using preallocated workspace
        std::fill(ws.box_to_loc.begin(), ws.box_to_loc.begin() + static_cast<ptrdiff_t>(wN), -1);
        ws.loc_to_cell.clear();

        const int start_box = (ts.tr - wr0) * ww + (ts.tc - wc0);
        ws.box_to_loc[static_cast<size_t>(start_box)] = 0;
        ws.loc_to_cell.push_back(ts.tr * W + ts.tc);
        int qh = 0, qt = 0;
        ws.bfs_q[static_cast<size_t>(qt++)] = start_box;

        while (qh < qt) {
          const int bidx = ws.bfs_q[static_cast<size_t>(qh++)];
          const int lr = bidx / ww;
          const int lc = bidx % ww;
          const int gr = wr0 + lr;
          const int gc = wc0 + lc;
          const double ru = uniform_res ? 1.0 : res_p[static_cast<size_t>(gr) * static_cast<size_t>(W) + static_cast<size_t>(gc)];
          for (int nb = 0; nb < n_nb; ++nb) {
            const int ngr = gr + dr[nb];
            const int ngc = gc + dc[nb];
            if (ngr < wr0 || ngr > wr1 || ngc < wc0 || ngc > wc1) continue;
            const int64_t row_offset = static_cast<int64_t>(ngr) - ts.tr;
            const int64_t col_offset = static_cast<int64_t>(ngc) - ts.tc;
            const int64_t d2 = row_offset * row_offset + col_offset * col_offset;
            if (d2 > r2_lim) continue;
            const int gcell = ngr * W + ngc;
            if (!passable[static_cast<size_t>(gcell)]) continue;
            if (get_edge_g(gr, gc, ngr, ngc, ru) <= 0.0) continue;
            const int nbox = (ngr - wr0) * ww + (ngc - wc0);
            if (ws.box_to_loc[static_cast<size_t>(nbox)] >= 0) continue;
            ws.box_to_loc[static_cast<size_t>(nbox)] = static_cast<int>(ws.loc_to_cell.size());
            ws.loc_to_cell.push_back(gcell);
            ws.bfs_q[static_cast<size_t>(qt++)] = nbox;
          }
        }

        const int M = static_cast<int>(ws.loc_to_cell.size());
        if (M <= 1) continue;

        // Compute active sources connected to target (outside target block)
        double sum_src = 0.0;
        ws.b_vec.assign(static_cast<size_t>(M), 0.0);
        for (int u = 1; u < M; ++u) {
          const int gcell = ws.loc_to_cell[static_cast<size_t>(u)];
          const int gr = gcell / W;
          const int gc = gcell % W;
          if (gr >= ts.r0 && gr <= ts.r1 && gc >= ts.c0 && gc <= ts.c1) continue;
          const double sv = src_p[static_cast<size_t>(gcell)];
          if (std::isfinite(sv) && sv > source_threshold && sv > 0.0) {
            ws.b_vec[static_cast<size_t>(u)] = sv;
            sum_src += sv;
          }
        }
        if (sum_src <= 0.0) continue;

        // Exact Omniscape.jl injection scaling: total injected current == target_strength
        const double scale_inj = ts.target_strength / sum_src;
        for (int u = 1; u < M; ++u) {
          if (ws.b_vec[static_cast<size_t>(u)] > 0.0) ws.b_vec[static_cast<size_t>(u)] *= scale_inj;
        }

        // Build local CSR graph directly from box_to_loc using preallocated workspace
        ws.Gloc.n = M;
        ws.Gloc.row_ptr.resize(static_cast<size_t>(M) + 1);
        ws.Gloc.row_ptr[0] = 0;
        ws.Gloc.diag.resize(static_cast<size_t>(M));
        ws.Gloc.col_idx.clear();
        ws.Gloc.edge_g.clear();

        for (int u = 0; u < M; ++u) {
          const int gcell = ws.loc_to_cell[static_cast<size_t>(u)];
          const int gr = gcell / W;
          const int gc = gcell % W;
          const double ru = uniform_res ? 1.0 : res_p[static_cast<size_t>(gcell)];
          double d_acc = 0.0;
          for (int nb = 0; nb < n_nb; ++nb) {
            const int ngr = gr + dr[nb];
            const int ngc = gc + dc[nb];
            if (ngr < wr0 || ngr > wr1 || ngc < wc0 || ngc > wc1) continue;
            const int nbox = (ngr - wr0) * ww + (ngc - wc0);
            const int v = ws.box_to_loc[static_cast<size_t>(nbox)];
            if (v < 0) continue;
            const double g = get_edge_g(gr, gc, ngr, ngc, ru);
            if (g <= 0.0) continue;
            ws.Gloc.col_idx.push_back(v);
            ws.Gloc.edge_g.push_back(g);
            d_acc += g;
          }
          ws.Gloc.diag[static_cast<size_t>(u)] = d_acc;
          ws.Gloc.row_ptr[static_cast<size_t>(u + 1)] = ws.Gloc.col_idx.size();
        }

        // Ground node 0 (the target cell), solve single-threaded inside window reusing workspace
        fb_circ::PCGResult pres = fb_circ::solve_jacobi_pcg(
          ws.Gloc, ws.b_vec, 0, tol, max_iter, 1, ws.V_loc, &ws.V_sc_loc, &ws.pcg_ws
        );
        fb_circ::compute_node_current(ws.Gloc, ws.V_sc_loc, pres.g_scale, ws.b_vec, 0, ts.target_strength, ws.curr_loc);

        auto& upd = batch_updates[static_cast<size_t>(k)];
        upd.resize(static_cast<size_t>(M));
        for (int u = 0; u < M; ++u) {
          upd[static_cast<size_t>(u)] = std::make_pair(ws.loc_to_cell[static_cast<size_t>(u)], ws.curr_loc[static_cast<size_t>(u)]);
        }

        b_solved[static_cast<size_t>(k)] = 1;
        b_conv[static_cast<size_t>(k)]   = pres.converged ? 1 : 0;
        b_iters[static_cast<size_t>(k)]  = pres.iterations;
        b_kirch[static_cast<size_t>(k)]  = pres.kirchhoff_resid;
        } catch (...) {
          omp_err.capture();
        }
      }
      omp_err.rethrow_if_error();

      // Deterministic fixed-order accumulation (1T == 2T == 4T; Audit G3)
      for (int k = 0; k < blen; ++k) {
        if (!b_solved[static_cast<size_t>(k)]) continue;
        ps.n_solves++;
        if (!b_conv[static_cast<size_t>(k)]) {
          ps.all_converged = false;
          ps.n_nonconverged++;
        }
        if (b_iters[static_cast<size_t>(k)] > ps.max_iters) ps.max_iters = b_iters[static_cast<size_t>(k)];
        if (b_kirch[static_cast<size_t>(k)] > ps.max_kirch) ps.max_kirch = b_kirch[static_cast<size_t>(k)];
        const auto& upd = batch_updates[static_cast<size_t>(k)];
        for (size_t u = 0; u < upd.size(); ++u) {
          out_curr[static_cast<size_t>(upd[u].first)] += upd[u].second;
        }
      }
    }
    return ps;
  };

  std::vector<double> cum_current;
  PassStats ps_main = run_pass(false, cum_current);

  NumericVector curr_out(static_cast<R_xlen_t>(N));
  for (size_t i = 0; i < N; ++i) curr_out[static_cast<R_xlen_t>(i)] = cum_current[i];

  RObject fp_out = R_NilValue;
  RObject nc_out = R_NilValue;
  PassStats ps_null;

  if (compute_null) {
    std::vector<double> fp_vec;
    ps_null = run_pass(true, fp_vec);
    NumericVector fp_r(static_cast<R_xlen_t>(N));
    NumericVector nc_r(static_cast<R_xlen_t>(N));
    for (size_t i = 0; i < N; ++i) {
      fp_r[static_cast<R_xlen_t>(i)] = fp_vec[i];
      if (passable[i] && std::isfinite(fp_vec[i]) && fp_vec[i] > 0.0) {
        nc_r[static_cast<R_xlen_t>(i)] = cum_current[i] / fp_vec[i];
      } else {
        nc_r[static_cast<R_xlen_t>(i)] = NA_REAL;
      }
    }
    fp_out = fp_r;
    nc_out = nc_r;
  }

  return List::create(
    _["current"]               = curr_out,
    _["flow_potential"]        = fp_out,
    _["norm_current"]          = nc_out,
    _["n_targets"]             = n_targets,
    _["n_solves"]              = ps_main.n_solves + (compute_null ? ps_null.n_solves : 0),
    _["n_nonconverged"]        = ps_main.n_nonconverged + (compute_null ? ps_null.n_nonconverged : 0),
    _["all_converged"]         = ps_main.all_converged && (!compute_null || ps_null.all_converged),
    _["max_kirchhoff_residual"]= std::max(ps_main.max_kirch, compute_null ? ps_null.max_kirch : 0.0),
    _["max_iterations"]        = std::max(ps_main.max_iters, compute_null ? ps_null.max_iters : 0),
    _["tol"]                   = tol
  );
}
