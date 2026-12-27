// Provenance: extracted from fastbiodiv@63b61f4 src/biodiv_v02.cpp:940-1190 (prioritize_core_area_cpp)
//   and src/biodiv_v04.cpp:1890-2044 (build_branch_bits_u64_cpp, prioritize_phylo_curves_cpp).
#include <Rcpp.h>
#include "fc_omp_guard.h"
#include "fc_packed_words.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

static inline int ctz64_v2(uint64_t x) noexcept {
#if defined(__GNUC__) || defined(__clang__)
  return __builtin_ctzll(x);
#else
  int c = 0;
  while ((x & 1ULL) == 0ULL) { x >>= 1; ++c; }
  return c;
#endif
}

} // namespace

namespace fb4 {

static inline int ctz64(uint64_t x) noexcept {
#if defined(__GNUC__) || defined(__clang__)
  return __builtin_ctzll(x);
#else
  int c = 0;
  while ((x & 1ULL) == 0ULL) { x >>= 1; ++c; }
  return c;
#endif
}

} // namespace fb4

// 5. C++17 OpenMP Zonation-Style Core-Area (CAZ) / Additive Benefit Function (ABF) Conservation Prioritization
// [[Rcpp::export(rng = false)]]
List prioritize_core_area_cpp(RawVector bits_raw,
                              double n_cells_d,
                              int n_sp,
                              NumericVector sp_weights,
                              NumericVector cell_cost,
                              LogicalVector locked_in,
                              int rule_code = 0,
                              double abf_z = 0.25,
                              int warp_factor = 1,
                              int n_threads = 1) {
  if (!std::isfinite(n_cells_d) || n_cells_d < 0.0 || n_sp < 0) {
    stop("Invalid dimensions in `prioritize_core_area_cpp`.");
  }
  size_t n_cells = static_cast<size_t>(n_cells_d);
  size_t W_sp = static_cast<size_t>((static_cast<int64_t>(n_sp) + 63LL) / 64LL);
  size_t expected_bytes = fc::safe_mul_size(
    static_cast<int64_t>(fc::safe_mul_size(static_cast<int64_t>(n_cells), static_cast<int64_t>(W_sp), "prioritize_core_area_cpp")),
    8LL, "prioritize_core_area_cpp"
  );
  if (static_cast<size_t>(bits_raw.size()) != expected_bytes) stop("`bits_raw` size mismatch.");
  const fc::PackedWords bits(RAW_RO(bits_raw));
  const double* sw = REAL(sp_weights);
  const double* cc = REAL(cell_cost);
  bool has_lock = (locked_in.size() == static_cast<R_xlen_t>(n_cells));
  const int* lock_p = has_lock ? LOGICAL(locked_in) : nullptr;

#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif

  // Collect occupied cells and initial species range counts
  std::vector<uint32_t> active;
  active.reserve(n_cells);
  std::vector<double> R_init(static_cast<size_t>(n_sp), 0.0);
  for (size_t i = 0; i < n_cells; ++i) {
    const fc::PackedWords row = bits + i * W_sp;
    bool any_sp = false;
    for (size_t w = 0; w < W_sp; ++w) {
      uint64_t u = row[w];
      if (!u) continue;
      any_sp = true;
      int base = static_cast<int>(w << 6);
      while (u) {
        R_init[static_cast<size_t>(base + ctz64_v2(u))] += 1.0;
        u &= (u - 1ULL);
      }
    }
    if (any_sp) active.push_back(static_cast<uint32_t>(i));
  }

  size_t n_occ = active.size();
  NumericVector rank_01(static_cast<R_xlen_t>(n_cells), NA_REAL);
  IntegerVector rem_ord(static_cast<R_xlen_t>(n_cells), NA_INTEGER);

  // Representation curve grid across 0..100% protected area (101 points)
  NumericVector pct_grid(101), mean_rep(101, 0.0), min_rep(101, 0.0), med_rep(101, 0.0);
  IntegerVector n_sp_ge30(101, 0), n_sp_ge10(101, 0), n_sp_any(101, 0);
  for (int p = 0; p <= 100; ++p) pct_grid[p] = static_cast<double>(p);

  if (n_occ == 0) {
    return List::create(_["rank_01"] = rank_01, _["removal_order"] = rem_ord,
                        _["curves"] = DataFrame::create(
                          _["pct_protected"] = pct_grid, _["mean_prop"] = mean_rep,
                          _["median_prop"] = med_rep, _["min_prop"] = min_rep,
                          _["n_spp_ge_30pct"] = n_sp_ge30, _["n_spp_ge_10pct"] = n_sp_ge10,
                          _["n_spp_any"] = n_sp_any));
  }

  std::vector<double> R_rem = R_init;
  std::vector<double> sp_val(static_cast<size_t>(n_sp), 0.0);
  std::vector<std::pair<double, uint32_t>> scored;
  scored.reserve(n_occ);

  // Track exact removal sequence (0 = lowest priority, n_occ-1 = highest priority!)
  std::vector<uint32_t> removed_seq;
  removed_seq.reserve(n_occ);

  int wf = std::max(1, warp_factor);
  int n_present_spp = 0;
  for (int s = 0; s < n_sp; ++s) if (R_init[static_cast<size_t>(s)] > 0.0) ++n_present_spp;

  // Separate unlocked vs locked-in cells: unlocked cells are removed BEFORE locked-in PAs
  std::vector<uint32_t> pool_free, pool_lock;
  for (uint32_t cid : active) {
    if (has_lock && lock_p[cid] == TRUE) pool_lock.push_back(cid);
    else pool_free.push_back(cid);
  }

  auto run_removal_pool = [&](std::vector<uint32_t>& cur_pool) {
    while (!cur_pool.empty()) {
      // Precompute marginal species loss weight once per iteration in O(n_sp)!
      for (int s = 0; s < n_sp; ++s) {
        double rr = R_rem[static_cast<size_t>(s)];
        if (rr <= 0.0) { sp_val[static_cast<size_t>(s)] = 0.0; continue; }
        if (rule_code == 0) {
          // Core-Area Zonation (CAZ): w_s / R_rem[s] (protect rarest remaining fraction)
          sp_val[static_cast<size_t>(s)] = sw[s] / rr;
        } else {
          // Additive Benefit Function (ABF): w_s * ((rr/R0)^z - ((rr-1)/R0)^z)
          double r0 = R_init[static_cast<size_t>(s)];
          double f1 = std::pow(rr / r0, abf_z);
          double f0 = (rr > 1.0) ? std::pow((rr - 1.0) / r0, abf_z) : 0.0;
          sp_val[static_cast<size_t>(s)] = sw[s] * (f1 - f0);
        }
      }

      size_t m = cur_pool.size();
      scored.resize(m);

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
      for (int64_t ii = 0; ii < static_cast<int64_t>(m); ++ii) {
        uint32_t cid = cur_pool[static_cast<size_t>(ii)];
        const fc::PackedWords row = bits + static_cast<size_t>(cid) * W_sp;
        double delta = 0.0;
        if (rule_code == 0) {
          double mx = 0.0;
          double tie_sum = 0.0;
          for (size_t w = 0; w < W_sp; ++w) {
            uint64_t u = row[w];
            int base = static_cast<int>(w << 6);
            while (u) {
              double sv = sp_val[static_cast<size_t>(base + ctz64_v2(u))];
              if (sv > mx) mx = sv;
              tie_sum += sv;
              u &= (u - 1ULL);
            }
          }
          // Tiny tie-breaker favors higher secondary richness when max rarity ties
          delta = mx + 1e-9 * tie_sum;
        } else {
          for (size_t w = 0; w < W_sp; ++w) {
            uint64_t u = row[w];
            int base = static_cast<int>(w << 6);
            while (u) {
              delta += sp_val[static_cast<size_t>(base + ctz64_v2(u))];
              u &= (u - 1ULL);
            }
          }
        }
        double cost = (cc[cid] > 0.0 && std::isfinite(cc[cid])) ? cc[cid] : 1.0;
        scored[static_cast<size_t>(ii)] = std::make_pair(delta / cost, cid);
      }

      size_t batch = std::min(m, static_cast<size_t>(wf));
      if (batch < m) {
        std::nth_element(scored.begin(), scored.begin() + static_cast<ptrdiff_t>(batch), scored.end(),
                         [](const std::pair<double, uint32_t>& a, const std::pair<double, uint32_t>& b) {
                           return (a.first != b.first) ? (a.first < b.first) : (a.second < b.second);
                         });
        std::sort(scored.begin(), scored.begin() + static_cast<ptrdiff_t>(batch),
                  [](const std::pair<double, uint32_t>& a, const std::pair<double, uint32_t>& b) {
                    return (a.first != b.first) ? (a.first < b.first) : (a.second < b.second);
                  });
      } else {
        std::sort(scored.begin(), scored.end(),
                  [](const std::pair<double, uint32_t>& a, const std::pair<double, uint32_t>& b) {
                    return (a.first != b.first) ? (a.first < b.first) : (a.second < b.second);
                  });
      }

      for (size_t k = 0; k < batch; ++k) {
        uint32_t cid = scored[k].second;
        removed_seq.push_back(cid);
        const fc::PackedWords row = bits + static_cast<size_t>(cid) * W_sp;
        for (size_t w = 0; w < W_sp; ++w) {
          uint64_t u = row[w];
          int base = static_cast<int>(w << 6);
          while (u) {
            R_rem[static_cast<size_t>(base + ctz64_v2(u))] -= 1.0;
            u &= (u - 1ULL);
          }
        }
      }

      cur_pool.resize(m - batch);
      for (size_t k = batch; k < m; ++k) cur_pool[k - batch] = scored[k].second;
    }
  };

  run_removal_pool(pool_free);
  run_removal_pool(pool_lock);

  // Assign continuous 0..1 priority rank (1.0 = highest priority last-removed core!)
  double* rp = REAL(rank_01);
  int* op = INTEGER(rem_ord);
  for (size_t k = 0; k < n_occ; ++k) {
    uint32_t cid = removed_seq[k];
    op[cid] = static_cast<int>(k + 1ULL);
    rp[cid] = (n_occ > 1ULL) ? (static_cast<double>(k) / static_cast<double>(n_occ - 1ULL)) : 1.0;
  }

  // Exact top-p% species representation curves by sweeping backwards from highest-priority cell!
  std::vector<double> R_prot(static_cast<size_t>(n_sp), 0.0);
  std::vector<double> props;
  props.reserve(static_cast<size_t>(n_present_spp));
  size_t added_so_far = 0;

  for (int p = 0; p <= 100; ++p) {
    size_t target = static_cast<size_t>(std::lround((static_cast<double>(p) / 100.0) * static_cast<double>(n_occ)));
    if (target > n_occ) target = n_occ;
    while (added_so_far < target) {
      uint32_t cid = removed_seq[n_occ - 1ULL - added_so_far];
      const fc::PackedWords row = bits + static_cast<size_t>(cid) * W_sp;
      for (size_t w = 0; w < W_sp; ++w) {
        uint64_t u = row[w];
        int base = static_cast<int>(w << 6);
        while (u) {
          R_prot[static_cast<size_t>(base + ctz64_v2(u))] += 1.0;
          u &= (u - 1ULL);
        }
      }
      ++added_so_far;
    }
    props.clear();
    double sm = 0.0, mn = 1.0;
    int g30 = 0, g10 = 0, gany = 0;
    for (int s = 0; s < n_sp; ++s) {
      if (R_init[static_cast<size_t>(s)] <= 0.0) continue;
      double pr = R_prot[static_cast<size_t>(s)] / R_init[static_cast<size_t>(s)];
      props.push_back(pr);
      sm += pr;
      if (pr < mn) mn = pr;
      if (pr >= 0.30 - 1e-12) ++g30;
      if (pr >= 0.10 - 1e-12) ++g10;
      if (pr > 0.0) ++gany;
    }
    if (!props.empty()) {
      std::sort(props.begin(), props.end());
      size_t mid = props.size() / 2ULL;
      double md = (props.size() % 2ULL == 1ULL) ? props[mid] : 0.5 * (props[mid - 1ULL] + props[mid]);
      mean_rep[p]  = sm / static_cast<double>(props.size());
      med_rep[p]   = md;
      min_rep[p]   = mn;
      n_sp_ge30[p] = g30;
      n_sp_ge10[p] = g10;
      n_sp_any[p]  = gany;
    }
  }

  return List::create(
    _["rank_01"]       = rank_01,
    _["removal_order"] = rem_ord,
    _["curves"]        = DataFrame::create(
      _["pct_protected"]  = pct_grid,
      _["mean_prop"]      = mean_rep,
      _["median_prop"]    = med_rep,
      _["min_prop"]       = min_rep,
      _["n_spp_ge_30pct"] = n_sp_ge30,
      _["n_spp_ge_10pct"] = n_sp_ge10,
      _["n_spp_any"]      = n_sp_any
    )
  );
}

// ============================================================================
// 6. Bit-Packed Phylogenetic Branch Occupancy & Zero-Copy C++ Branch Curves
// ============================================================================
// [[Rcpp::export(rng = false)]]
RawVector build_branch_bits_u64_cpp(RawVector bits_raw,
                                    double n_cells_d,
                                    int n_sp,
                                    RawVector edge_bits_raw,
                                    int n_edges,
                                    int n_threads = 1) {
  if (!std::isfinite(n_cells_d) || n_cells_d < 0 || n_sp <= 0 || n_edges <= 0) stop("Invalid dimensions in `build_branch_bits_u64_cpp`.");
  const size_t nc  = static_cast<size_t>(n_cells_d);
  const size_t Wsp = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  const size_t We  = (static_cast<size_t>(n_edges) + 63ULL) / 64ULL;
  const size_t in_bytes = fc::safe_mul_size(static_cast<int64_t>(fc::safe_mul_size(static_cast<int64_t>(nc), static_cast<int64_t>(Wsp), "build_branch_bits_u64_cpp")), 8LL, "build_branch_bits_u64_cpp");
  const size_t eb_bytes = fc::safe_mul_size(static_cast<int64_t>(fc::safe_mul_size(static_cast<int64_t>(n_edges), static_cast<int64_t>(Wsp), "build_branch_bits_u64_cpp")), 8LL, "build_branch_bits_u64_cpp");
  const size_t out_bytes = fc::safe_mul_size(static_cast<int64_t>(fc::safe_mul_size(static_cast<int64_t>(nc), static_cast<int64_t>(We), "build_branch_bits_u64_cpp")), 8LL, "build_branch_bits_u64_cpp");
  if (static_cast<size_t>(bits_raw.size()) < in_bytes) stop("Truncated `bits_raw` buffer.");
  if (static_cast<size_t>(edge_bits_raw.size()) < eb_bytes) {
    stop("Truncated `edge_bits_raw` buffer.");
  }

  const fc::PackedWords bits(RAW_RO(bits_raw));
  const fc::PackedWords ebits(RAW_RO(edge_bits_raw));

  RawVector out_raw(static_cast<R_xlen_t>(out_bytes));
  unsigned char* out = RAW(out_raw);
  if (out_bytes > 0) std::memset(out, 0, out_bytes);

#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1 && nc >= 1024)
#endif
  for (int64_t ii = 0; ii < static_cast<int64_t>(nc); ++ii) {
    size_t i = static_cast<size_t>(ii);
    const fc::PackedWords row = bits + i * Wsp;
    unsigned char* dst = out + i * We * sizeof(uint64_t);
    for (int e = 0; e < n_edges; ++e) {
      const fc::PackedWords eb = ebits + static_cast<size_t>(e) * Wsp;
      bool hit = false;
      for (size_t w = 0; w < Wsp; ++w) {
        if ((row[w] & eb[w]) != 0ULL) { hit = true; break; }
      }
      if (hit) dst[static_cast<size_t>(e >> 3)] |= 1U << (e & 7);
    }
  }
  return out_raw;
}

// Compute 0..100% phylogenetic branch representation curves directly on bitsets
// using the EXACT same occupied-cell denominator as prioritize_core_area_cpp!
// [[Rcpp::export(rng = false)]]
DataFrame prioritize_phylo_curves_cpp(RawVector b_bits_raw,
                                      double n_cells_d,
                                      int n_edges,
                                      NumericVector edge_len,
                                      IntegerVector removal_order) {
  if (!std::isfinite(n_cells_d) || n_cells_d < 0 || n_edges < 0) stop("Invalid dimensions in `prioritize_phylo_curves_cpp`.");
  const size_t nc = static_cast<size_t>(n_cells_d);
  const size_t We = (static_cast<size_t>(n_edges) + 63ULL) / 64ULL;
  const size_t req_bytes = fc::safe_mul_size(static_cast<int64_t>(fc::safe_mul_size(static_cast<int64_t>(nc), static_cast<int64_t>(We), "prioritize_phylo_curves_cpp")), 8LL, "prioritize_phylo_curves_cpp");
  if (static_cast<size_t>(b_bits_raw.size()) < req_bytes) stop("Truncated `b_bits_raw`.");
  if (edge_len.size() != n_edges || static_cast<size_t>(removal_order.size()) != nc) {
    stop("Dimension mismatch in `prioritize_phylo_curves_cpp`.");
  }
  const fc::PackedWords bits(RAW_RO(b_bits_raw));
  const double* el = REAL(edge_len);
  const int* rem = INTEGER(removal_order);

  // Reconstruct exact occupied removal order (1..n_occ, NA for unoccupied)
  size_t n_occ = 0;
  for (size_t i = 0; i < nc; ++i) {
    if (rem[i] != NA_INTEGER && rem[i] > 0) ++n_occ;
  }
  std::vector<uint32_t> removed_seq(n_occ, 0);
  std::vector<double> R_init(static_cast<size_t>(n_edges), 0.0);
  for (size_t i = 0; i < nc; ++i) {
    int rk = rem[i];
    if (rk != NA_INTEGER && rk >= 1 && static_cast<size_t>(rk) <= n_occ) {
      removed_seq[static_cast<size_t>(rk - 1)] = static_cast<uint32_t>(i);
      const fc::PackedWords row = bits + i * We;
      for (size_t w = 0; w < We; ++w) {
        uint64_t u = row[w];
        int base = static_cast<int>(w << 6);
        while (u) {
          int e = base + fb4::ctz64(u);
          if (e < n_edges) R_init[static_cast<size_t>(e)] += 1.0;
          u &= (u - 1ULL);
        }
      }
    }
  }

  double tot_L = 0.0;
  for (int e = 0; e < n_edges; ++e) {
    if (R_init[static_cast<size_t>(e)] > 0.0 && el[e] > 0.0) tot_L += el[e];
  }

  NumericVector pct_grid(101), pd_any(101, 0.0), pd_wt(101, 0.0);
  IntegerVector n_br_30(101, 0);
  for (int p = 0; p <= 100; ++p) pct_grid[p] = static_cast<double>(p);

  if (n_occ == 0) {
    return DataFrame::create(
      _["pct_protected"]       = pct_grid,
      _["pd_any_prop"]         = pd_any,
      _["pd_weighted_prop"]    = pd_wt,
      _["n_branches_ge_30pct"] = n_br_30,
      _["stringsAsFactors"]    = false
    );
  }

  std::vector<double> R_prot(static_cast<size_t>(n_edges), 0.0);
  size_t added = 0;
  for (int p = 0; p <= 100; ++p) {
    size_t target = static_cast<size_t>(std::lround((static_cast<double>(p) / 100.0) * static_cast<double>(n_occ)));
    if (target > n_occ) target = n_occ;
    while (added < target) {
      uint32_t cid = removed_seq[n_occ - 1ULL - added];
      const fc::PackedWords row = bits + static_cast<size_t>(cid) * We;
      for (size_t w = 0; w < We; ++w) {
        uint64_t u = row[w];
        int base = static_cast<int>(w << 6);
        while (u) {
          int e = base + fb4::ctz64(u);
          if (e < n_edges) R_prot[static_cast<size_t>(e)] += 1.0;
          u &= (u - 1ULL);
        }
      }
      ++added;
    }
    double l_any = 0.0, l_wt = 0.0;
    int g30 = 0;
    for (int e = 0; e < n_edges; ++e) {
      double ri = R_init[static_cast<size_t>(e)];
      if (ri <= 0.0) continue;
      double pr = R_prot[static_cast<size_t>(e)] / ri;
      if (pr >= 0.30 - 1e-12) ++g30;
      if (el[e] > 0.0) {
        if (pr > 0.0) l_any += el[e];
        l_wt += pr * el[e];
      }
    }
    pd_any[p]  = (tot_L > 0.0) ? (l_any / tot_L) : 0.0;
    pd_wt[p]   = (tot_L > 0.0) ? (l_wt / tot_L) : 0.0;
    n_br_30[p] = g30;
  }

  return DataFrame::create(
    _["pct_protected"]       = pct_grid,
    _["pd_any_prop"]         = pd_any,
    _["pd_weighted_prop"]    = pd_wt,
    _["n_branches_ge_30pct"] = n_br_30,
    _["stringsAsFactors"]    = false
  );
}
