// Provenance: extracted from fastbiodiv@63b61f4 src/biodiv_macro.cpp.
// Moved kernels: sum_edge_bitset_cpp (L1266-1310), edge2_ed2_cpp (L1405-1531).
// Copied helpers/kernels (also retained in fastbiodiv): ctz64 (L30-38), validate_packed_bits_strict (L173-196),
//   pack_edge_desc_u64_cpp (L293-312), fair_proportion_ed_cpp (L1312-1403).
#include <Rcpp.h>
#include "fc_omp_guard.h"
#include "fc_packed_words.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

static inline int ctz64(uint64_t x) noexcept {
#if defined(__GNUC__) || defined(__clang__)
  return __builtin_ctzll(x);
#else
  int c = 0;
  while ((x & 1ULL) == 0ULL) { x >>= 1; ++c; }
  return c;
#endif
}

// Strict ingress check for cell-major uint64 bit-packed matrices:
// verifies exact byte length and zero unused padding bits when (n_sp % 64) != 0.
static inline void validate_packed_bits_strict(const RawVector& bits_raw,
                                               size_t n_cells,
                                               int n_sp,
                                               const char* ctx) {
  if (n_sp < 0) stop(std::string(ctx) + ": `n_sp` must be non-negative.");
  size_t W = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  size_t n_words = fc::safe_mul_size(static_cast<int64_t>(n_cells), static_cast<int64_t>(W), ctx);
  size_t expected_bytes = fc::safe_mul_size(static_cast<int64_t>(n_words), static_cast<int64_t>(sizeof(uint64_t)), ctx);
  if (static_cast<size_t>(bits_raw.size()) != expected_bytes) {
    stop(std::string(ctx) + ": bit-packed buffer byte length does not match n_cells * ceil(n_sp/64) * 8.");
  }
  if (n_cells == 0 || W == 0) return;
  int rem = n_sp & 63;
  if (rem != 0) {
    uint64_t invalid_mask = ~((1ULL << rem) - 1ULL);
    const fc::PackedWords words(RAW_RO(bits_raw));
    for (size_t i = 0; i < n_cells; ++i) {
      if ((words[i * W + (W - 1ULL)] & invalid_mask) != 0ULL) {
        stop(std::string(ctx) + ": dirty padding bits detected beyond declared `n_sp`.");
      }
    }
  }
}

} // namespace

// Provenance: copied from fastbiodiv@63b61f4 src/biodiv_macro.cpp:293-312.
// [[Rcpp::export(rng = false)]]
RawVector pack_edge_desc_u64_cpp(List desc_list, int n_sp) {
  if (n_sp < 0) stop("`n_sp` must be non-negative.");
  size_t n_edges = static_cast<size_t>(desc_list.size());
  size_t W = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  size_t n_words = fc::safe_mul_size(static_cast<int64_t>(n_edges), static_cast<int64_t>(W), "pack_edge_desc_u64_cpp");
  size_t n_bytes = fc::safe_mul_size(static_cast<int64_t>(n_words), static_cast<int64_t>(sizeof(uint64_t)), "pack_edge_desc_u64_cpp");
  RawVector out(static_cast<R_xlen_t>(n_bytes));
  if (n_edges == 0 || W == 0) return out;
  unsigned char* dst = RAW(out);
  std::memset(dst, 0, n_bytes);

  for (size_t e = 0; e < n_edges; ++e) {
    IntegerVector tips = desc_list[static_cast<R_xlen_t>(e)];
    for (int k = 0; k < tips.size(); ++k) {
      int s0 = tips[k] - 1;
      if (s0 >= 0 && s0 < n_sp) {
        dst[e * W * sizeof(uint64_t) + static_cast<size_t>(s0 >> 3)] |= 1U << (s0 & 7);
      }
    }
  }
  return out;
}

// [[Rcpp::export(rng = false)]]
NumericVector sum_edge_bitset_cpp(RawVector bits_raw,
                                  double n_cells_d,
                                  int n_sp,
                                  NumericVector sp_edge,
                                  int n_threads = 1) {
  if (!std::isfinite(n_cells_d) || n_cells_d < 0.0) stop("`n_cells_d` must be non-negative and finite.");
  if (n_sp < 0) stop("`n_sp` must be non-negative.");
  if (sp_edge.size() != n_sp) stop("`sp_edge` length must equal `n_sp`.");
  size_t n_cells = static_cast<size_t>(n_cells_d);
  size_t W = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  validate_packed_bits_strict(bits_raw, n_cells, n_sp, "sum_edge_bitset_cpp");
  const fc::PackedWords bits(RAW_RO(bits_raw));
  const double* ev = REAL(sp_edge);

  std::vector<double> e_clean(static_cast<size_t>(n_sp), 0.0);
  for (int s = 0; s < n_sp; ++s) {
    if (std::isfinite(ev[s])) e_clean[static_cast<size_t>(s)] = ev[s];
  }

  NumericVector out(static_cast<R_xlen_t>(n_cells));
  double* op = REAL(out);

#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
  for (int64_t ii = 0; ii < static_cast<int64_t>(n_cells); ++ii) {
    size_t i = static_cast<size_t>(ii);
    const fc::PackedWords cb = bits + i * W;
    double acc = 0.0;
    for (size_t w = 0; w < W; ++w) {
      uint64_t u = cb[w];
      size_t base = w << 6;
      while (u) {
        int b = ctz64(u);
        acc += e_clean[base + static_cast<size_t>(b)];
        u &= (u - 1ULL);
      }
    }
    op[i] = acc;
  }
  return out;
}

// Provenance: copied from fastbiodiv@63b61f4 src/biodiv_macro.cpp:1312-1403 (also used by fastbiodiv::biodiv_rsr).
// Iterative O(V + E) exact Fair-Proportion Evolutionary Distinctiveness (Isaac et al. 2007)
// Works on arbitrary edge ordering (no ape::reorder.phylo needed) and polytomies.
// [[Rcpp::export(rng = false)]]
NumericVector fair_proportion_ed_cpp(IntegerVector parent0,
                                     IntegerVector child0,
                                     NumericVector edge_len,
                                     int n_tips,
                                     int n_nodes) {
  int E = parent0.size();
  int V = n_tips + n_nodes;
  if (child0.size() != E || edge_len.size() != E) {
    stop("`parent0`, `child0`, and `edge_len` must have identical lengths.");
  }
  if (n_tips < 1 || V < n_tips) {
    stop("Invalid tree dimensions.");
  }

  const int* pp = INTEGER(parent0);
  const int* cp = INTEGER(child0);
  const double* ep = REAL(edge_len);

  std::vector<int> head(static_cast<size_t>(V), -1);
  std::vector<int> next_e(static_cast<size_t>(E), -1);
  std::vector<int> in_deg(static_cast<size_t>(V), 0);
  std::vector<int> par_of(static_cast<size_t>(V), -1);
  std::vector<int> in_edge(static_cast<size_t>(V), -1);

  for (int e = 0; e < E; ++e) {
    int p = pp[e];
    int c = cp[e];
    if (p < 0 || p >= V || c < 0 || c >= V) {
      stop("Edge node index out of range.");
    }
    next_e[static_cast<size_t>(e)] = head[static_cast<size_t>(p)];
    head[static_cast<size_t>(p)] = e;
    ++in_deg[static_cast<size_t>(c)];
    par_of[static_cast<size_t>(c)] = p;
    in_edge[static_cast<size_t>(c)] = e;
  }

  // Iterative DFS pre-order from every root (in_deg == 0)
  std::vector<int> order;
  order.reserve(static_cast<size_t>(V));
  std::vector<int> stk;
  stk.reserve(static_cast<size_t>(V));
  for (int u = 0; u < V; ++u) {
    if (in_deg[static_cast<size_t>(u)] == 0) {
      stk.push_back(u);
    }
  }
  while (!stk.empty()) {
    int u = stk.back();
    stk.pop_back();
    order.push_back(u);
    for (int e = head[static_cast<size_t>(u)]; e != -1; e = next_e[static_cast<size_t>(e)]) {
      stk.push_back(cp[e]);
    }
  }

  // Post-order: count descendant tips per node
  std::vector<int> n_desc(static_cast<size_t>(V), 0);
  for (int t = 0; t < n_tips; ++t) {
    n_desc[static_cast<size_t>(t)] = 1;
  }
  for (size_t k = order.size(); k-- > 0;) {
    int u = order[k];
    int p = par_of[static_cast<size_t>(u)];
    if (p >= 0) {
      n_desc[static_cast<size_t>(p)] += n_desc[static_cast<size_t>(u)];
    }
  }

  // Pre-order: accumulate edge_length / n_desc[child] down to every tip
  std::vector<double> ed(static_cast<size_t>(V), 0.0);
  for (size_t k = 0; k < order.size(); ++k) {
    int u = order[k];
    int p = par_of[static_cast<size_t>(u)];
    if (p >= 0) {
      int e = in_edge[static_cast<size_t>(u)];
      int nd = n_desc[static_cast<size_t>(u)];
      ed[static_cast<size_t>(u)] = ed[static_cast<size_t>(p)] +
        ((nd > 0) ? (ep[e] / static_cast<double>(nd)) : 0.0);
    }
  }

  NumericVector out(n_tips);
  double* op = REAL(out);
  for (int t = 0; t < n_tips; ++t) {
    op[t] = ed[static_cast<size_t>(t)];
  }
  return out;
}

// Iterative O(V + E) division-free exact Gumbs et al. (2023) ED2 calculator:
//   ED2_i = L_term(i) + sum_{e=(u->v) in anc(i), v != i} L_e * prod_{k in desc(v) \ {i}} p_k
// Works on arbitrary edge ordering, arbitrary polytomies, and zero probabilities (p_k = 0) with zero divisions.
// [[Rcpp::export(rng = false)]]
NumericVector edge2_ed2_cpp(IntegerVector parent0,
                            IntegerVector child0,
                            NumericVector edge_len,
                            NumericVector p_ext,
                            int n_tips,
                            int n_nodes) {
  int E = parent0.size();
  int V = n_tips + n_nodes;
  if (child0.size() != E || edge_len.size() != E) {
    stop("`parent0`, `child0`, and `edge_len` must have identical lengths.");
  }
  if (n_tips < 1 || V < n_tips) {
    stop("Invalid tree dimensions.");
  }
  if (p_ext.size() != n_tips) {
    stop("`p_ext` length must equal `n_tips`.");
  }

  const int* pp = INTEGER(parent0);
  const int* cp = INTEGER(child0);
  const double* ep = REAL(edge_len);
  const double* pv = REAL(p_ext);

  for (int t = 0; t < n_tips; ++t) {
    double pt = pv[t];
    if (!std::isfinite(pt) || pt < 0.0 || pt > 1.0) {
      stop("`p_ext` must contain finite probabilities in [0, 1].");
    }
  }

  std::vector<int> head(static_cast<size_t>(V), -1);
  std::vector<int> next_e(static_cast<size_t>(E), -1);
  std::vector<int> in_deg(static_cast<size_t>(V), 0);
  std::vector<int> par_of(static_cast<size_t>(V), -1);
  std::vector<int> in_edge(static_cast<size_t>(V), -1);

  for (int e = 0; e < E; ++e) {
    int p = pp[e];
    int c = cp[e];
    if (p < 0 || p >= V || c < 0 || c >= V) {
      stop("Edge node index out of range.");
    }
    if (!std::isfinite(ep[e]) || ep[e] < 0.0) {
      stop("`edge_len` must contain finite non-negative branch lengths.");
    }
    next_e[static_cast<size_t>(e)] = head[static_cast<size_t>(p)];
    head[static_cast<size_t>(p)] = e;
    ++in_deg[static_cast<size_t>(c)];
    par_of[static_cast<size_t>(c)] = p;
    in_edge[static_cast<size_t>(c)] = e;
  }

  // Iterative DFS pre-order from every root (in_deg == 0)
  std::vector<int> order;
  order.reserve(static_cast<size_t>(V));
  std::vector<int> stk;
  stk.reserve(static_cast<size_t>(V));
  for (int u = 0; u < V; ++u) {
    if (in_deg[static_cast<size_t>(u)] == 0) {
      stk.push_back(u);
    }
  }
  while (!stk.empty()) {
    int u = stk.back();
    stk.pop_back();
    order.push_back(u);
    for (int e = head[static_cast<size_t>(u)]; e != -1; e = next_e[static_cast<size_t>(e)]) {
      stk.push_back(cp[e]);
    }
  }

  // Post-order: P[u] = prod_{k in desc(u)} p_k
  std::vector<double> P(static_cast<size_t>(V), 1.0);
  for (int t = 0; t < n_tips; ++t) {
    P[static_cast<size_t>(t)] = pv[t];
  }
  for (size_t k = order.size(); k-- > 0;) {
    int u = order[k];
    int p = par_of[static_cast<size_t>(u)];
    if (p >= 0) {
      P[static_cast<size_t>(p)] *= P[static_cast<size_t>(u)];
    }
  }

  // Pre-order: prefix/suffix sibling products without any division
  std::vector<double> D(static_cast<size_t>(V), 0.0);
  std::vector<int> ch_nodes;
  std::vector<int> ch_edges;
  std::vector<double> pref;
  for (size_t k = 0; k < order.size(); ++k) {
    int u = order[k];
    ch_nodes.clear();
    ch_edges.clear();
    for (int e = head[static_cast<size_t>(u)]; e != -1; e = next_e[static_cast<size_t>(e)]) {
      ch_nodes.push_back(cp[e]);
      ch_edges.push_back(e);
    }
    size_t deg = ch_nodes.size();
    if (deg == 0) continue;

    pref.resize(deg);
    double acc = 1.0;
    for (size_t i = 0; i < deg; ++i) {
      pref[i] = acc;
      acc *= P[static_cast<size_t>(ch_nodes[i])];
    }
    double suff = 1.0;
    double du = D[static_cast<size_t>(u)];
    for (size_t i = deg; i-- > 0;) {
      int c = ch_nodes[i];
      double sib_prod = pref[i] * suff;
      D[static_cast<size_t>(c)] = ep[ch_edges[i]] + du * sib_prod;
      suff *= P[static_cast<size_t>(c)];
    }
  }

  NumericVector out(n_tips);
  double* op = REAL(out);
  for (int t = 0; t < n_tips; ++t) {
    op[t] = D[static_cast<size_t>(t)];
  }
  return out;
}
