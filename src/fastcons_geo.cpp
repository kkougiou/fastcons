// Provenance: extracted from fastbiodiv@63b61f4 src/biodiv_v03_geo.cpp.
// Moved kernels: vocc_gradient_cpp, vocc_analogue_cpp, patch_connectivity_cpp.
// Copied kernel (also retained in fastbiodiv for biodiv_phylogeography): fb3g::run_dijkstra_grid & dijkstra_corridor_cpp.

#include <Rcpp.h>
#include "fc_omp_guard.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <queue>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace fb3g {

static constexpr double EARTH_R_KM = 6371.0088;
static constexpr double PI_V3      = 3.14159265358979323846;
static constexpr double RAD_FACTOR = PI_V3 / 180.0;
static constexpr double DEG_FACTOR = 180.0 / PI_V3;

static inline double haversine_km(double lon1, double lat1, double lon2, double lat2) noexcept {
  double dlat = (lat2 - lat1) * RAD_FACTOR;
  double dlon = (lon2 - lon1) * RAD_FACTOR;
  double s1 = std::sin(0.5 * dlat);
  double s2 = std::sin(0.5 * dlon);
  double a = s1 * s1 + std::cos(lat1 * RAD_FACTOR) * std::cos(lat2 * RAD_FACTOR) * s2 * s2;
  if (a > 1.0) a = 1.0;
  if (a < 0.0) a = 0.0;
  return 2.0 * EARTH_R_KM * std::asin(std::sqrt(a));
}

static inline double bearing_deg_2d(double x1, double y1, double x2, double y2, bool is_ll) noexcept {
  if (x1 == x2 && y1 == y2) return NA_REAL;
  if (!is_ll) {
    double b = std::atan2(x2 - x1, y2 - y1) * DEG_FACTOR;
    if (b < 0.0) b += 360.0;
    return b;
  }
  double p1 = y1 * RAD_FACTOR, p2 = y2 * RAD_FACTOR;
  double dl = (x2 - x1) * RAD_FACTOR;
  double yy = std::sin(dl) * std::cos(p2);
  double xx = std::cos(p1) * std::sin(p2) - std::sin(p1) * std::cos(p2) * std::cos(dl);
  double b = std::atan2(yy, xx) * DEG_FACTOR;
  if (b < 0.0) b += 360.0;
  return b;
}

// Hash map for up to 4 integer climate bucket keys -> bucket id
struct ClimBucketKey {
  int64_t k[4];
  int nd;
  bool operator==(const ClimBucketKey& o) const noexcept {
    for (int i = 0; i < nd; ++i) if (k[i] != o.k[i]) return false;
    return true;
  }
};

struct FlatClimHash {
  std::vector<ClimBucketKey> keys;
  std::vector<int32_t> vals;
  std::vector<uint8_t> used;
  size_t mask = 0;
  size_t count = 0;

  static inline uint64_t hash_key(const ClimBucketKey& b) noexcept {
    uint64_t h = 14695981039346656037ULL;
    for (int i = 0; i < b.nd; ++i) {
      uint64_t v = static_cast<uint64_t>(b.k[i]);
      v ^= v >> 30; v *= 0xBF58476D1CE4E5B9ULL;
      v ^= v >> 27; v *= 0x94D049BB133111EBULL;
      h ^= v; h *= 1099511628211ULL;
    }
    return h;
  }

  void init(size_t expected) {
    size_t cap = 64;
    while (cap < expected * 2ULL) cap <<= 1;
    keys.resize(cap);
    vals.assign(cap, -1);
    used.assign(cap, 0);
    mask = cap - 1ULL;
    count = 0;
  }

  void grow() {
    size_t ncap = keys.size() << 1;
    size_t nmask = ncap - 1ULL;
    std::vector<ClimBucketKey> nk(ncap);
    std::vector<int32_t> nv(ncap, -1);
    std::vector<uint8_t> nu(ncap, 0);
    for (size_t i = 0; i < keys.size(); ++i) {
      if (!used[i]) continue;
      size_t pos = static_cast<size_t>(hash_key(keys[i])) & nmask;
      while (nu[pos]) pos = (pos + 1ULL) & nmask;
      nk[pos] = keys[i]; nv[pos] = vals[i]; nu[pos] = 1;
    }
    keys.swap(nk); vals.swap(nv); used.swap(nu); mask = nmask;
  }

  int32_t find_or_insert(const ClimBucketKey& k, int32_t next_id) {
    if ((count + 1ULL) * 2ULL > keys.size()) grow();
    size_t pos = static_cast<size_t>(hash_key(k)) & mask;
    for (;;) {
      if (!used[pos]) {
        used[pos] = 1; keys[pos] = k; vals[pos] = next_id; ++count;
        return next_id;
      }
      if (keys[pos] == k) return vals[pos];
      pos = (pos + 1ULL) & mask;
    }
  }

  inline int32_t find(const ClimBucketKey& k) const noexcept {
    size_t pos = static_cast<size_t>(hash_key(k)) & mask;
    for (;;) {
      if (!used[pos]) return -1;
      if (keys[pos] == k) return vals[pos];
      pos = (pos + 1ULL) & mask;
    }
  }
};

// Reusable 8-neighbour binary-heap Dijkstra on a resistance grid (64-bit safe indexing!)
static void run_dijkstra_grid(const double* res, int H, int W,
                              const double* dx_row_m, double dy_m,
                              const std::vector<int>& sources,
                              std::vector<double>& dist,
                              std::vector<int64_t>* parent_opt) {
  const size_t N = static_cast<size_t>(H) * static_cast<size_t>(W);
  const double INF = std::numeric_limits<double>::infinity();
  dist.assign(N, INF);
  if (parent_opt) parent_opt->assign(N, -1);

  using Node = std::pair<double, int64_t>;
  std::priority_queue<Node, std::vector<Node>, std::greater<Node>> pq;
  for (int s : sources) {
    if (s < 0 || static_cast<size_t>(s) >= N) continue;
    double rs = res[static_cast<size_t>(s)];
    if (!std::isfinite(rs) || rs <= 0.0) continue;
    if (dist[static_cast<size_t>(s)] > 0.0) {
      dist[static_cast<size_t>(s)] = 0.0;
      pq.push({0.0, static_cast<int64_t>(s)});
    }
  }

  static constexpr int dr[8] = {-1, -1, -1,  0, 0,  1, 1, 1};
  static constexpr int dc[8] = {-1,  0,  1, -1, 1, -1, 0, 1};
  const int64_t W64 = static_cast<int64_t>(W);

  while (!pq.empty()) {
    auto [d_u, u] = pq.top();
    pq.pop();
    if (d_u > dist[static_cast<size_t>(u)]) continue;
    int64_t r = u / W64;
    int64_t c = u - r * W64;
    double ru = res[static_cast<size_t>(u)];

    for (int k = 0; k < 8; ++k) {
      int64_t nr = r + dr[k];
      int64_t nc = c + dc[k];
      if (nr < 0 || nr >= H || nc < 0 || nc >= W) continue;
      int64_t v = nr * W64 + nc;
      double rv = res[static_cast<size_t>(v)];
      if (!std::isfinite(rv) || rv <= 0.0) continue;
      double dx_m = 0.5 * (dx_row_m[r] + dx_row_m[nr]);
      double step_m = (dr[k] == 0) ? dx_m :
                      (dc[k] == 0) ? dy_m :
                                     std::hypot(dx_m, dy_m);
      double nd = d_u + 0.5 * (ru + rv) * step_m;
      if (nd < dist[static_cast<size_t>(v)]) {
        dist[static_cast<size_t>(v)] = nd;
        if (parent_opt) (*parent_opt)[static_cast<size_t>(v)] = u;
        pq.push({nd, v});
      }
    }
  }
}

struct DisjointSet {
  std::vector<int32_t> p;
  explicit DisjointSet(size_t n) : p(n) {
    for (size_t i = 0; i < n; ++i) p[i] = static_cast<int32_t>(i);
  }
  int32_t find(int32_t x) noexcept {
    while (p[static_cast<size_t>(x)] != x) {
      p[static_cast<size_t>(x)] = p[static_cast<size_t>(p[static_cast<size_t>(x)])];
      x = p[static_cast<size_t>(x)];
    }
    return x;
  }
  void unite(int32_t a, int32_t b) noexcept {
    a = find(a); b = find(b);
    if (a != b) { if (a < b) p[static_cast<size_t>(b)] = a; else p[static_cast<size_t>(a)] = b; }
  }
};

} // namespace fb3g

// 1. C++17 OpenMP Gradient-Based Climate Velocity (Loarie 2009 / Burrows 2011 / Horn 3x3)
// [[Rcpp::export(rng = false)]]
List vocc_gradient_cpp(NumericVector cur_v,
                       NumericVector fut_v,
                       int H, int W,
                       NumericVector dx_row_m,
                       double dy_m,
                       double dt_yr = 50.0,
                       double min_grad_per_km = 1e-4,
                       int n_threads = 1) {
  if (H <= 0 || W <= 0) stop("`H` and `W` must be positive.");
  const size_t N = fc::safe_mul_size(H, W, "vocc_gradient_cpp");
  if (static_cast<size_t>(cur_v.size()) != N || static_cast<size_t>(fut_v.size()) != N) {
    stop("`cur_v` and `fut_v` length must equal H * W.");
  }
  if (dx_row_m.size() != H) stop("`dx_row_m` length must equal H.");
  const double* cur = REAL(cur_v);
  const double* fut = REAL(fut_v);
  const double* dxr = REAL(dx_row_m);
  const double dy_km = dy_m / 1000.0;

  NumericVector vel_out(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector tr_out(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector sg_out(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector br_out(static_cast<R_xlen_t>(N), NA_REAL);
  double* vp = REAL(vel_out); double* tp = REAL(tr_out);
  double* gp = REAL(sg_out);  double* bp = REAL(br_out);

#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1 && N >= 4096)
#endif
  for (int r = 0; r < H; ++r) {
    double dx_km = dxr[r] / 1000.0;
    for (int c = 0; c < W; ++c) {
      size_t idx = static_cast<size_t>(r) * static_cast<size_t>(W) + static_cast<size_t>(c);
      double c0 = cur[idx], f0 = fut[idx];
      if (!std::isfinite(c0) || !std::isfinite(f0)) continue;

      double tr = (f0 - c0) / dt_yr;
      tp[idx] = tr;

      auto get_v = [&](int rr, int cc, double& val) -> bool {
        if (rr < 0 || rr >= H || cc < 0 || cc >= W) return false;
        double v = cur[static_cast<size_t>(rr) * static_cast<size_t>(W) + static_cast<size_t>(cc)];
        if (!std::isfinite(v)) return false;
        val = v;
        return true;
      };

      // Horn (1981) 3x3 weighted gradient with graceful coastal/edge fallback
      double dz_dx = NA_REAL, dz_dy = NA_REAL;
      double a = 0.0, b = 0.0, cc_v = 0.0, d = 0.0, f = 0.0, g = 0.0, h = 0.0, ii_v = 0.0;
      bool ha = get_v(r - 1, c - 1, a), hb = get_v(r - 1, c, b), hc = get_v(r - 1, c + 1, cc_v);
      bool hd = get_v(r,     c - 1, d),                           hf = get_v(r,     c + 1, f);
      bool hg = get_v(r + 1, c - 1, g), hh = get_v(r + 1, c, h), hi = get_v(r + 1, c + 1, ii_v);

      double wx_num = 0.0, wx_den = 0.0;
      if (hc && ha) { wx_num += (cc_v - a); wx_den += 2.0 * dx_km; }
      if (hf && hd) { wx_num += 2.0 * (f - d); wx_den += 4.0 * dx_km; }
      if (hi && hg) { wx_num += (ii_v - g); wx_den += 2.0 * dx_km; }
      if (wx_den > 0.0) {
        dz_dx = wx_num / wx_den;
      } else if (hf) {
        dz_dx = (f - c0) / dx_km;
      } else if (hd) {
        dz_dx = (c0 - d) / dx_km;
      } else {
        dz_dx = 0.0;
      }

      double wy_num = 0.0, wy_den = 0.0;
      if (ha && hg) { wy_num += (a - g); wy_den += 2.0 * dy_km; }
      if (hb && hh) { wy_num += 2.0 * (b - h); wy_den += 4.0 * dy_km; }
      if (hc && hi) { wy_num += (cc_v - ii_v); wy_den += 2.0 * dy_km; }
      if (wy_den > 0.0) {
        dz_dy = wy_num / wy_den;
      } else if (hb) {
        dz_dy = (b - c0) / dy_km;
      } else if (hh) {
        dz_dy = (c0 - h) / dy_km;
      } else {
        dz_dy = 0.0;
      }

      double gmag = std::hypot(dz_dx, dz_dy);
      gp[idx] = gmag;
      double g_eff = std::max(gmag, min_grad_per_km);
      vp[idx] = tr / g_eff;
      if (gmag > 1e-12 && std::abs(tr) > 1e-12) {
        // Warming (tr > 0) shifts towards cooler areas (-grad); cooling shifts towards warmer (+grad)
        double vx = (tr > 0.0) ? -dz_dx : dz_dx;
        double vy = (tr > 0.0) ? -dz_dy : dz_dy;
        double ang = std::atan2(vx, vy) * fb3g::DEG_FACTOR;
        if (ang < 0.0) ang += 360.0;
        bp[idx] = ang;
      }
    }
  }

  return List::create(
    _["velocity_km_yr"] = vel_out,
    _["temp_rate"]      = tr_out,
    _["spat_grad"]      = sg_out,
    _["bearing_deg"]    = br_out
  );
}

// 2. C++17 OpenMP Exact Multivariate Distance-Based Climate Analogue Velocity (Hamann 2015 / dVoCC)
// Exact climate-bucket spatial hash: checks 3^D_idx adjacent climate bins -> 100% exact to brute force!
// [[Rcpp::export(rng = false)]]
List vocc_analogue_cpp(NumericMatrix cur_mat,
                       NumericMatrix fut_mat,
                       NumericVector x,
                       NumericVector y,
                       NumericVector tol,
                       double dt_yr = 50.0,
                       bool is_lonlat = false,
                       double max_dist_km = 1e9,
                       int n_threads = 1) {
  const int N = cur_mat.nrow();
  const int D = cur_mat.ncol();
  if (fut_mat.nrow() != N || fut_mat.ncol() != D || x.size() != N || y.size() != N || tol.size() != D) {
    stop("Dimension mismatch in `vocc_analogue_cpp`.");
  }

  const double* cm = REAL(cur_mat);
  const double* fm = REAL(fut_mat);
  const double* px = REAL(x);
  const double* py = REAL(y);
  const double* tv = REAL(tol);

  // Select up to 3 highest-spread dimensions for exact 3^nd climate bucket indexing
  int nd = std::min(3, D);
  std::vector<int> key_dims(static_cast<size_t>(nd));
  if (D <= 3) {
    for (int d = 0; d < D; ++d) key_dims[static_cast<size_t>(d)] = d;
  } else {
    std::vector<std::pair<double, int>> spr(static_cast<size_t>(D));
    for (int d = 0; d < D; ++d) {
      double mn = std::numeric_limits<double>::infinity(), mx = -std::numeric_limits<double>::infinity();
      const double* col = fm + static_cast<size_t>(d) * static_cast<size_t>(N);
      for (int i = 0; i < N; ++i) {
        if (std::isfinite(col[i])) { if (col[i] < mn) mn = col[i]; if (col[i] > mx) mx = col[i]; }
      }
      spr[static_cast<size_t>(d)] = { (mx - mn) / std::max(1e-12, tv[d]), d };
    }
    std::sort(spr.begin(), spr.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
    for (int k = 0; k < nd; ++k) key_dims[static_cast<size_t>(k)] = spr[static_cast<size_t>(k)].second;
  }

  // Filter finite future cells & insert into climate-bucket CSR index
  std::vector<int> fut_valid;
  fut_valid.reserve(static_cast<size_t>(N));
  std::vector<int32_t> fut_bid;
  fut_bid.reserve(static_cast<size_t>(N));
  fb3g::FlatClimHash hmap;
  hmap.init(std::min<size_t>(static_cast<size_t>(N), 16384ULL));
  int32_t n_buckets = 0;

  for (int j = 0; j < N; ++j) {
    if (!std::isfinite(px[j]) || !std::isfinite(py[j])) continue;
    bool ok = true;
    for (int d = 0; d < D; ++d) {
      if (!std::isfinite(fm[static_cast<size_t>(d) * static_cast<size_t>(N) + static_cast<size_t>(j)])) { ok = false; break; }
    }
    if (!ok) continue;
    fb3g::ClimBucketKey key{};
    key.nd = nd;
    for (int k = 0; k < nd; ++k) {
      int d = key_dims[static_cast<size_t>(k)];
      key.k[k] = static_cast<int64_t>(std::floor(fm[static_cast<size_t>(d) * static_cast<size_t>(N) + static_cast<size_t>(j)] / tv[d]));
    }
    int32_t bid = hmap.find_or_insert(key, n_buckets);
    if (bid == n_buckets) ++n_buckets;
    fut_valid.push_back(j);
    fut_bid.push_back(bid);
  }

  // CSR layout of future cells by climate bucket
  size_t nf = fut_valid.size();
  std::vector<int> b_off(static_cast<size_t>(n_buckets) + 1ULL, 0);
  for (size_t i = 0; i < nf; ++i) b_off[static_cast<size_t>(fut_bid[i]) + 1ULL]++;
  for (int b = 1; b <= n_buckets; ++b) b_off[static_cast<size_t>(b)] += b_off[static_cast<size_t>(b - 1)];
  std::vector<int> b_cur = b_off;
  std::vector<int> csr_j(nf);
  for (size_t i = 0; i < nf; ++i) {
    csr_j[static_cast<size_t>(b_cur[static_cast<size_t>(fut_bid[i])]++)] = fut_valid[i];
  }

  // Row-major future climate values indexed by CSR order for cache locality!
  std::vector<double> csr_fval(nf * static_cast<size_t>(D));
  std::vector<double> csr_fx(nf), csr_fy(nf);
  for (size_t p = 0; p < nf; ++p) {
    int j = csr_j[p];
    csr_fx[p] = px[j]; csr_fy[p] = py[j];
    for (int d = 0; d < D; ++d) {
      csr_fval[p * static_cast<size_t>(D) + static_cast<size_t>(d)] =
        fm[static_cast<size_t>(d) * static_cast<size_t>(N) + static_cast<size_t>(j)];
    }
  }

  // Precompute 3^nd offset tuples
  int n_off = 1;
  for (int k = 0; k < nd; ++k) n_off *= 3;
  std::vector<int> offs(static_cast<size_t>(n_off) * static_cast<size_t>(nd));
  for (int o = 0; o < n_off; ++o) {
    int tmp = o;
    for (int k = 0; k < nd; ++k) {
      offs[static_cast<size_t>(o) * static_cast<size_t>(nd) + static_cast<size_t>(k)] = (tmp % 3) - 1;
      tmp /= 3;
    }
  }

  NumericVector dist_km(N, NA_REAL), vel_km_yr(N, NA_REAL), bearing_v(N, NA_REAL);
  IntegerVector match_id(N, NA_INTEGER);
  LogicalVector no_an(N, NA_LOGICAL);
  double* dk = REAL(dist_km); double* vk = REAL(vel_km_yr); double* br = REAL(bearing_v);
  int* mid = INTEGER(match_id); int* na_p = LOGICAL(no_an);

#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif
  const double max_d_m = max_dist_km * 1000.0;

  fc::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1 && N >= 256)
#endif
  {
    std::vector<double> cq;
    bool local_ok = true;
    try {
      cq.resize(static_cast<size_t>(D));
    } catch (...) {
      local_ok = false;
      omp_err.capture();
    }
    fb3g::ClimBucketKey qkey, nkey;
    qkey.nd = nd; nkey.nd = nd;

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 64)
#endif
    for (int i = 0; i < N; ++i) {
      if (!local_ok || omp_err.has_error()) continue;
      if (!std::isfinite(px[i]) || !std::isfinite(py[i])) continue;
      bool ok = true;
      for (int d = 0; d < D; ++d) {
        double v = cm[static_cast<size_t>(d) * static_cast<size_t>(N) + static_cast<size_t>(i)];
        if (!std::isfinite(v)) { ok = false; break; }
        cq[static_cast<size_t>(d)] = v;
      }
      if (!ok) continue;

      for (int k = 0; k < nd; ++k) {
        int d = key_dims[static_cast<size_t>(k)];
        qkey.k[k] = static_cast<int64_t>(std::floor(cq[static_cast<size_t>(d)] / tv[d]));
      }

      double xi = px[i], yi = py[i];
      double best_d = is_lonlat ? max_dist_km : max_d_m;
      int best_j = -1;

      for (int o = 0; o < n_off; ++o) {
        for (int k = 0; k < nd; ++k) {
          nkey.k[k] = qkey.k[k] + offs[static_cast<size_t>(o) * static_cast<size_t>(nd) + static_cast<size_t>(k)];
        }
        int32_t bid = hmap.find(nkey);
        if (bid < 0) continue;
        int p0 = b_off[static_cast<size_t>(bid)], p1 = b_off[static_cast<size_t>(bid) + 1ULL];
        for (int p = p0; p < p1; ++p) {
          const double* fv = csr_fval.data() + static_cast<size_t>(p) * static_cast<size_t>(D);
          bool match = true;
          for (int d = 0; d < D; ++d) {
            if (std::abs(fv[d] - cq[static_cast<size_t>(d)]) > tv[d]) { match = false; break; }
          }
          if (!match) continue;

          if (!is_lonlat) {
            double dx = csr_fx[static_cast<size_t>(p)] - xi;
            if (std::abs(dx) > best_d) continue;
            double dy = csr_fy[static_cast<size_t>(p)] - yi;
            if (std::abs(dy) > best_d) continue;
            double dm = std::hypot(dx, dy);
            if (dm < best_d || (dm == best_d && (best_j < 0 || csr_j[static_cast<size_t>(p)] < best_j))) {
              best_d = dm;
              best_j = csr_j[static_cast<size_t>(p)];
            }
          } else {
            double dkm = fb3g::haversine_km(xi, yi, csr_fx[static_cast<size_t>(p)], csr_fy[static_cast<size_t>(p)]);
            if (dkm < best_d || (dkm == best_d && (best_j < 0 || csr_j[static_cast<size_t>(p)] < best_j))) {
              best_d = dkm;
              best_j = csr_j[static_cast<size_t>(p)];
            }
          }
        }
      }

      if (best_j < 0) {
        na_p[i] = TRUE;
      } else {
        na_p[i] = FALSE;
        double d_km = is_lonlat ? best_d : (best_d / 1000.0);
        dk[i]  = d_km;
        vk[i]  = d_km / dt_yr;
        mid[i] = best_j + 1;
        br[i]  = fb3g::bearing_deg_2d(xi, yi, px[best_j], py[best_j], is_lonlat);
      }
    }
  }
  omp_err.rethrow_if_error();

  return List::create(
    _["dist_km"]        = dist_km,
    _["velocity_km_yr"] = vel_km_yr,
    _["bearing_deg"]    = bearing_v,
    _["match_cell"]     = match_id,
    _["no_analogue"]    = no_an
  );
}

// 3. C++17 Binary-Heap 8-Neighbour Dijkstra Cumulative Cost & Least-Cost Corridor
// [[Rcpp::export(rng = false)]]
List dijkstra_corridor_cpp(NumericVector res_grid,
                           int H, int W,
                           NumericVector dx_row_m,
                           double dy_m,
                           IntegerVector src_cells_1based,
                           IntegerVector dst_cells_1based) {
  if (H <= 0 || W <= 0) stop("`H` and `W` must be positive.");
  const size_t N = fc::safe_mul_size(H, W, "dijkstra_corridor_cpp");
  if (static_cast<size_t>(res_grid.size()) != N) stop("`res_grid` length must equal H * W.");
  if (dx_row_m.size() != H) stop("`dx_row_m` length must equal H.");
  if (!std::isfinite(dy_m) || dy_m <= 0.0) stop("`dy_m` must be strictly positive and finite.");
  const double* res = REAL(res_grid);
  const double* dxr = REAL(dx_row_m);

  std::vector<int> src(static_cast<size_t>(src_cells_1based.size()));
  for (int i = 0; i < src_cells_1based.size(); ++i) {
    int c = src_cells_1based[i];
    if (c == NA_INTEGER || c < 1 || static_cast<size_t>(c) > N) stop("`src_cells_1based` out of bounds.");
    src[static_cast<size_t>(i)] = c - 1;
  }

  std::vector<double> d_src;
  std::vector<int64_t> parent;
  fb3g::run_dijkstra_grid(res, H, W, dxr, dy_m, src, d_src, &parent);

  NumericVector cost_src(static_cast<R_xlen_t>(N), NA_REAL);
  double* csp = REAL(cost_src);
  for (size_t i = 0; i < N; ++i) if (std::isfinite(d_src[i])) csp[i] = d_src[i];

  if (dst_cells_1based.size() == 0) {
    return List::create(_["cost_src"] = cost_src);
  }

  std::vector<int> dst(static_cast<size_t>(dst_cells_1based.size()));
  for (int i = 0; i < dst_cells_1based.size(); ++i) {
    int c = dst_cells_1based[i];
    if (c == NA_INTEGER || c < 1 || static_cast<size_t>(c) > N) stop("`dst_cells_1based` out of bounds.");
    dst[static_cast<size_t>(i)] = c - 1;
  }

  // Find optimal target cell & trace exact Least-Cost Path (LCP)
  double best_lcp = std::numeric_limits<double>::infinity();
  int64_t best_target = -1;
  for (int t : dst) {
    if (t >= 0 && static_cast<size_t>(t) < N && d_src[static_cast<size_t>(t)] < best_lcp) {
      best_lcp = d_src[static_cast<size_t>(t)];
      best_target = static_cast<int64_t>(t);
    }
  }

  std::vector<int> lcp_path;
  if (best_target >= 0) {
    int64_t cur = best_target;
    while (cur >= 0) {
      lcp_path.push_back(static_cast<int>(cur + 1));
      cur = parent[static_cast<size_t>(cur)];
    }
    std::reverse(lcp_path.begin(), lcp_path.end());
  }

  // Second Dijkstra from dst to build exact additive corridor surface (cost_src + cost_dst - lcp_cost)
  std::vector<double> d_dst;
  fb3g::run_dijkstra_grid(res, H, W, dxr, dy_m, dst, d_dst, nullptr);
  NumericVector cost_dst(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector corridor(static_cast<R_xlen_t>(N), NA_REAL);
  double* cdp = REAL(cost_dst);
  double* cop = REAL(corridor);
  for (size_t i = 0; i < N; ++i) {
    if (std::isfinite(d_dst[i])) cdp[i] = d_dst[i];
    if (std::isfinite(d_src[i]) && std::isfinite(d_dst[i]) && std::isfinite(best_lcp)) {
      cop[i] = std::max(0.0, d_src[i] + d_dst[i] - best_lcp);
    }
  }

  return List::create(
    _["cost_src"]  = cost_src,
    _["cost_dst"]  = cost_dst,
    _["corridor"]  = corridor,
    _["lcp_cost"]  = std::isfinite(best_lcp) ? best_lcp : NA_REAL,
    _["lcp_cells"] = wrap(lcp_path)
  );
}

// 4. C++17 OpenMP Patch-Network Connectivity (Saura IIC, PC, and exact dPC = dPCintra + dPCflux + dPCconnector)
// [[Rcpp::export(rng = false)]]
List patch_connectivity_cpp(IntegerVector bin_grid,
                            NumericVector area_grid,
                            int H, int W,
                            NumericVector dx_row_m,
                            double dy_m,
                            NumericVector res_grid,
                            bool use_resistance = false,
                            double disp_dist_m = 2000.0,
                            double total_landscape_area = 0.0,
                            int directions = 8,
                            int n_threads = 1) {
  if (H <= 0 || W <= 0) stop("`H` and `W` must be positive.");
  if (directions != 4 && directions != 8) stop("`directions` must be 4 or 8.");
  if (!std::isfinite(disp_dist_m) || disp_dist_m <= 0.0) stop("`disp_dist_m` must be strictly positive and finite.");
  if (!std::isfinite(dy_m) || dy_m <= 0.0) stop("`dy_m` must be strictly positive and finite.");
  if (total_landscape_area != 0.0 && (!std::isfinite(total_landscape_area) || total_landscape_area < 0.0)) {
    stop("`total_landscape_area` must be 0 (auto) or strictly positive and finite.");
  }
  const size_t N = fc::safe_mul_size(H, W, "patch_connectivity_cpp");
  if (static_cast<size_t>(bin_grid.size()) != N) stop("`bin_grid` length must equal H * W.");
  if (static_cast<size_t>(area_grid.size()) != N) stop("`area_grid` length must equal H * W.");
  if (dx_row_m.size() != H) stop("`dx_row_m` length must equal H.");
  if (use_resistance && static_cast<size_t>(res_grid.size()) != N) stop("`res_grid` length must equal H * W.");
  const int* bin = INTEGER(bin_grid);
  const double* ag = REAL(area_grid);
  const double* dxr = REAL(dx_row_m);
  const double* res = use_resistance ? REAL(res_grid) : nullptr;

  // Step 1: Union-Find connected-component habitat patches
  fb3g::DisjointSet dsu(N);
  const int n_nbr = (directions == 4) ? 2 : 4;
  static constexpr int dr_f[4] = {0, -1, -1, -1};
  static constexpr int dc_f[4] = {-1, 0, -1,  1};
  for (int r = 0; r < H; ++r) {
    for (int c = 0; c < W; ++c) {
      size_t u = static_cast<size_t>(r) * static_cast<size_t>(W) + static_cast<size_t>(c);
      if (bin[u] != 1) continue;
      for (int k = 0; k < n_nbr; ++k) {
        int nr = r + dr_f[k], nc = c + dc_f[k];
        if (nr < 0 || nr >= H || nc < 0 || nc >= W) continue;
        size_t v = static_cast<size_t>(nr) * static_cast<size_t>(W) + static_cast<size_t>(nc);
        if (bin[v] == 1) dsu.unite(static_cast<int32_t>(u), static_cast<int32_t>(v));
      }
    }
  }

  std::vector<int32_t> root_to_pid(N, -1);
  IntegerVector patch_id_grid(static_cast<R_xlen_t>(N), NA_INTEGER);
  int* pig = INTEGER(patch_id_grid);
  std::vector<double> p_area;
  std::vector<int> p_ncell;
  std::vector<double> p_sum_r, p_sum_c;
  std::vector<std::vector<int>> p_bndry; // boundary pixels per patch for exact edge-to-edge distance

  for (int r = 0; r < H; ++r) {
    for (int c = 0; c < W; ++c) {
      size_t u = static_cast<size_t>(r) * static_cast<size_t>(W) + static_cast<size_t>(c);
      if (bin[u] != 1) continue;
      int32_t rt = dsu.find(static_cast<int32_t>(u));
      int32_t pid = root_to_pid[static_cast<size_t>(rt)];
      if (pid < 0) {
        pid = static_cast<int32_t>(p_area.size());
        root_to_pid[static_cast<size_t>(rt)] = pid;
        p_area.push_back(0.0);
        p_ncell.push_back(0);
        p_sum_r.push_back(0.0);
        p_sum_c.push_back(0.0);
        p_bndry.emplace_back();
      }
      pig[u] = pid + 1;
      p_area[static_cast<size_t>(pid)]  += std::isfinite(ag[u]) ? ag[u] : 0.0;
      p_ncell[static_cast<size_t>(pid)] += 1;
      p_sum_r[static_cast<size_t>(pid)] += static_cast<double>(r);
      p_sum_c[static_cast<size_t>(pid)] += static_cast<double>(c);

      bool is_b = (r == 0 || r == H - 1 || c == 0 || c == W - 1);
      if (!is_b) {
        if (bin[u - 1] != 1 || bin[u + 1] != 1 || bin[u - static_cast<size_t>(W)] != 1 || bin[u + static_cast<size_t>(W)] != 1) {
          is_b = true;
        }
      }
      if (is_b) p_bndry[static_cast<size_t>(pid)].push_back(static_cast<int>(u));
    }
  }

  const int P = static_cast<int>(p_area.size());
  if (P == 0) {
    return List::create(
      _["n_patches"] = 0, _["IIC"] = 0.0, _["PC"] = 0.0,
      _["patch_id_grid"] = patch_id_grid,
      _["patches"] = DataFrame::create(),
      _["dist_mat"] = NumericMatrix(0, 0)
    );
  }

  double AL = total_landscape_area;
  if (!std::isfinite(AL) || AL <= 0.0) {
    AL = 0.0;
    for (size_t i = 0; i < N; ++i) if (std::isfinite(ag[i]) && ag[i] > 0.0) AL += ag[i];
  }
  double AL2 = AL * AL;

#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif

  // Step 2: Inter-patch distance matrix D_patch [P x P]
  NumericMatrix dist_mat(P, P);
  double* dm = REAL(dist_mat);
  std::fill(dm, dm + static_cast<size_t>(P) * static_cast<size_t>(P), std::numeric_limits<double>::infinity());
  for (int i = 0; i < P; ++i) dm[static_cast<size_t>(i) * static_cast<size_t>(P) + static_cast<size_t>(i)] = 0.0;

  if (use_resistance && res != nullptr) {
    // Parallel multi-source Dijkstra from each patch's boundary pixels!
    fc::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(nt) if(nt > 1 && P > 1)
#endif
    for (int i = 0; i < P; ++i) {
      if (omp_err.has_error()) continue;
      try {
        std::vector<double> d_i;
        fb3g::run_dijkstra_grid(res, H, W, dxr, dy_m, p_bndry[static_cast<size_t>(i)], d_i, nullptr);
        for (int j = 0; j < P; ++j) {
          if (j == i) continue;
          double mn = std::numeric_limits<double>::infinity();
          for (int u : p_bndry[static_cast<size_t>(j)]) {
            double v = d_i[static_cast<size_t>(u)];
            if (v < mn) mn = v;
          }
          dm[static_cast<size_t>(j) * static_cast<size_t>(P) + static_cast<size_t>(i)] = mn;
        }
      } catch (...) {
        omp_err.capture();
      }
    }
    omp_err.rethrow_if_error();
    // Symmetrize floating-point rounding
    for (int i = 0; i < P; ++i) {
      for (int j = i + 1; j < P; ++j) {
        double v = std::min(dm[static_cast<size_t>(j) * static_cast<size_t>(P) + static_cast<size_t>(i)],
                            dm[static_cast<size_t>(i) * static_cast<size_t>(P) + static_cast<size_t>(j)]);
        dm[static_cast<size_t>(j) * static_cast<size_t>(P) + static_cast<size_t>(i)] = v;
        dm[static_cast<size_t>(i) * static_cast<size_t>(P) + static_cast<size_t>(j)] = v;
      }
    }
  } else {
    // Exact cell-footprint edge-to-edge Euclidean distance between patch boundary pixels (in metres).
    // Requires uniform projected cell spacing (rejects row-varying geographic dx_row_m to avoid origin distortion).
    double dx_min = dxr[0], dx_max = dxr[0];
    for (int r = 1; r < H; ++r) {
      if (dxr[r] < dx_min) dx_min = dxr[r];
      if (dxr[r] > dx_max) dx_max = dxr[r];
    }
    if (!std::isfinite(dx_min) || !std::isfinite(dx_max) || dx_min <= 0.0 ||
        (dx_max - dx_min) > 1e-5 * dx_max) {
      stop("Euclidean patch connectivity requires a projected grid with uniform cell width (`dx_row_m`). Reproject geographic lon/lat rasters to an equal-area or metric CRS first.");
    }
    const double dx_const = 0.5 * (dx_min + dx_max);
    // Exact cell-footprint gap-squared metric: max(0, (|dc| - 1) * dx)^2 + max(0, (|dr| - 1) * dy)^2.
    // Monotone non-decreasing in (dc, dr) under IEEE-754 binary64, so bounding-box pruning is 0.0-ULP exact.
    auto gap_sq_m = [dx_const, dy_m](int dc, int dr) noexcept -> double {
      double gap_x = std::max(0.0, (static_cast<double>(dc) - 1.0) * dx_const);
      double gap_y = std::max(0.0, (static_cast<double>(dr) - 1.0) * dy_m);
      return gap_x * gap_x + gap_y * gap_y;
    };
    auto box_box_gap_sq = [&](int r0a, int r1a, int c0a, int c1a,
                              int r0b, int r1b, int c0b, int c1b) noexcept -> double {
      const int dr_lb = (r1a < r0b) ? (r0b - r1a) : ((r1b < r0a) ? (r0a - r1b) : 0);
      const int dc_lb = (c1a < c0b) ? (c0b - c1a) : ((c1b < c0a) ? (c0a - c1b) : 0);
      return gap_sq_m(dc_lb, dr_lb);
    };

    struct BndBlock {
      int r0, r1, c0, c1;
      size_t beg, end;
    };
    constexpr size_t BND_BLK_SZ = 32ULL;

    std::vector<std::vector<int>> br(static_cast<size_t>(P)), bc(static_cast<size_t>(P));
    std::vector<int> p_r0(static_cast<size_t>(P)), p_r1(static_cast<size_t>(P));
    std::vector<int> p_c0(static_cast<size_t>(P)), p_c1(static_cast<size_t>(P));
    std::vector<std::vector<BndBlock>> p_blks(static_cast<size_t>(P));

    for (int i = 0; i < P; ++i) {
      const auto& bvec = p_bndry[static_cast<size_t>(i)];
      const size_t nb = bvec.size();
      std::vector<std::pair<int, int>> coords;
      coords.reserve(nb);
      int rmin = H, rmax = -1, cmin = W, cmax = -1;
      for (int u : bvec) {
        int r = u / W, c = u - r * W;
        coords.emplace_back(r, c);
        if (r < rmin) rmin = r;
        if (r > rmax) rmax = r;
        if (c < cmin) cmin = c;
        if (c > cmax) cmax = c;
      }
      // Spatially group boundary pixels into 16-row horizontal strips sorted by column
      // so fixed-size blocks have tight 2D bounding boxes (min is order-invariant -> 0.0 ULP).
      std::sort(coords.begin(), coords.end(),
                [](const std::pair<int, int>& a, const std::pair<int, int>& b) {
                  const int sa = a.first >> 4;
                  const int sb = b.first >> 4;
                  if (sa != sb) return sa < sb;
                  if (a.second != b.second) return a.second < b.second;
                  return a.first < b.first;
                });
      auto& ri = br[static_cast<size_t>(i)];
      auto& ci = bc[static_cast<size_t>(i)];
      ri.resize(nb);
      ci.resize(nb);
      for (size_t k = 0; k < nb; ++k) {
        ri[k] = coords[k].first;
        ci[k] = coords[k].second;
      }
      p_r0[static_cast<size_t>(i)] = rmin;
      p_r1[static_cast<size_t>(i)] = rmax;
      p_c0[static_cast<size_t>(i)] = cmin;
      p_c1[static_cast<size_t>(i)] = cmax;

      auto& blks = p_blks[static_cast<size_t>(i)];
      blks.reserve((nb + BND_BLK_SZ - 1ULL) / BND_BLK_SZ);
      for (size_t beg = 0; beg < nb; beg += BND_BLK_SZ) {
        const size_t end = std::min(nb, beg + BND_BLK_SZ);
        int br0 = ri[beg], br1 = ri[beg], bc0 = ci[beg], bc1 = ci[beg];
        for (size_t k = beg + 1ULL; k < end; ++k) {
          if (ri[k] < br0) br0 = ri[k];
          if (ri[k] > br1) br1 = ri[k];
          if (ci[k] < bc0) bc0 = ci[k];
          if (ci[k] > bc1) bc1 = ci[k];
        }
        blks.push_back(BndBlock{br0, br1, bc0, bc1, beg, end});
      }
    }

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(nt) if(nt > 1 && P > 4)
#endif
    for (int i = 0; i < P - 1; ++i) {
      const auto& ri = br[static_cast<size_t>(i)];
      const auto& ci = bc[static_cast<size_t>(i)];
      const auto& blks_i = p_blks[static_cast<size_t>(i)];
      for (int j = i + 1; j < P; ++j) {
        const auto& rj = br[static_cast<size_t>(j)];
        const auto& cj = bc[static_cast<size_t>(j)];
        const auto& blks_j = p_blks[static_cast<size_t>(j)];
        const int rj0 = p_r0[static_cast<size_t>(j)], rj1 = p_r1[static_cast<size_t>(j)];
        const int cj0 = p_c0[static_cast<size_t>(j)], cj1 = p_c1[static_cast<size_t>(j)];

        double best_sq = std::numeric_limits<double>::infinity();
        if (!ri.empty() && !rj.empty()) {
          // Fast incumbent seed: pixel in patch i closest to patch j's bounding box -> scan patch j
          size_t seed_a = 0;
          double best_lb = std::numeric_limits<double>::infinity();
          for (size_t a = 0; a < ri.size(); ++a) {
            double lb = box_box_gap_sq(ri[a], ri[a], ci[a], ci[a], rj0, rj1, cj0, cj1);
            if (lb < best_lb) {
              best_lb = lb;
              seed_a = a;
              if (best_lb == 0.0) break;
            }
          }
          const int sra = ri[seed_a], sca = ci[seed_a];
          for (size_t b = 0; b < rj.size(); ++b) {
            double sq = gap_sq_m(std::abs(sca - cj[b]), std::abs(sra - rj[b]));
            if (sq < best_sq) {
              best_sq = sq;
              if (best_sq == 0.0) break;
            }
          }

          // Exact hierarchical 2D bounding-box pruning
          if (best_sq > 0.0) {
            for (size_t ia = 0; ia < blks_i.size() && best_sq > 0.0; ++ia) {
              const BndBlock& ba = blks_i[ia];
              if (box_box_gap_sq(ba.r0, ba.r1, ba.c0, ba.c1, rj0, rj1, cj0, cj1) >= best_sq) {
                continue;
              }
              for (size_t jb = 0; jb < blks_j.size() && best_sq > 0.0; ++jb) {
                const BndBlock& bb = blks_j[jb];
                if (box_box_gap_sq(ba.r0, ba.r1, ba.c0, ba.c1, bb.r0, bb.r1, bb.c0, bb.c1) >= best_sq) {
                  continue;
                }
                for (size_t a = ba.beg; a < ba.end && best_sq > 0.0; ++a) {
                  const int ra = ri[a], ca = ci[a];
                  if (box_box_gap_sq(ra, ra, ca, ca, bb.r0, bb.r1, bb.c0, bb.c1) >= best_sq) {
                    continue;
                  }
                  for (size_t b = bb.beg; b < bb.end; ++b) {
                    double sq = gap_sq_m(std::abs(ca - cj[b]), std::abs(ra - rj[b]));
                    if (sq < best_sq) {
                      best_sq = sq;
                      if (best_sq == 0.0) break;
                    }
                  }
                }
              }
            }
          }
        }
        double d_ij = std::sqrt(best_sq);
        dm[static_cast<size_t>(j) * static_cast<size_t>(P) + static_cast<size_t>(i)] = d_ij;
        dm[static_cast<size_t>(i) * static_cast<size_t>(P) + static_cast<size_t>(j)] = d_ij;
      }
    }
  }

  // Step 3: Exact IIC (BFS shortest topological hops) & PC (Floyd-Warshall max-product dispersal)
  const double alpha = (disp_dist_m > 0.0) ? (-std::log(0.5) / disp_dist_m) : 1e9;
  std::vector<double> p_dir(static_cast<size_t>(P) * static_cast<size_t>(P), 0.0);
  std::vector<std::vector<int>> adj(static_cast<size_t>(P));
  for (int i = 0; i < P; ++i) {
    p_dir[static_cast<size_t>(i) * static_cast<size_t>(P) + static_cast<size_t>(i)] = 1.0;
    for (int j = 0; j < P; ++j) {
      if (i == j) continue;
      double d = dm[static_cast<size_t>(j) * static_cast<size_t>(P) + static_cast<size_t>(i)];
      if (std::isfinite(d)) {
        p_dir[static_cast<size_t>(i) * static_cast<size_t>(P) + static_cast<size_t>(j)] = std::exp(-alpha * d);
        if (d <= disp_dist_m) adj[static_cast<size_t>(i)].push_back(j);
      }
    }
  }

  // Full IIC pass (caching hop matrix when P <= 4096 so degree<=1 leaves skip BFS at 0.0 ULP)
  const bool cache_iic_full = (P <= 4096);
  std::vector<int> iic_full_hops;
  if (cache_iic_full) iic_full_hops.assign(static_cast<size_t>(P) * static_cast<size_t>(P), -1);

  auto eval_iic_num_buf = [&](int skip_node, std::vector<int>& nl, std::vector<int>& q, bool record_full) -> double {
    double num = 0.0;
    for (int i = 0; i < P; ++i) {
      if (i == skip_node) continue;
      std::fill(nl.begin(), nl.end(), -1);
      int qh = 0, qt = 0;
      nl[static_cast<size_t>(i)] = 0;
      q[static_cast<size_t>(qt++)] = i;
      while (qh < qt) {
        int u = q[static_cast<size_t>(qh++)];
        int du = nl[static_cast<size_t>(u)];
        for (int v : adj[static_cast<size_t>(u)]) {
          if (v == skip_node || nl[static_cast<size_t>(v)] >= 0) continue;
          nl[static_cast<size_t>(v)] = du + 1;
          q[static_cast<size_t>(qt++)] = v;
        }
      }
      if (record_full) {
        int* hrow = iic_full_hops.data() + static_cast<size_t>(i) * static_cast<size_t>(P);
        std::copy(nl.begin(), nl.end(), hrow);
      }
      double ai = p_area[static_cast<size_t>(i)];
      for (int j = 0; j < P; ++j) {
        if (j == skip_node) continue;
        int h = nl[static_cast<size_t>(j)];
        if (h >= 0) num += (ai * p_area[static_cast<size_t>(j)]) / static_cast<double>(1 + h);
      }
    }
    return num;
  };

  auto sum_pc_mat_ordered = [&](const std::vector<double>& pstar, int skip_node) noexcept -> double {
    double num = 0.0;
    for (int i = 0; i < P; ++i) {
      if (i == skip_node) continue;
      double ai = p_area[static_cast<size_t>(i)];
      const double* row_i = pstar.data() + static_cast<size_t>(i) * static_cast<size_t>(P);
      for (int j = 0; j < P; ++j) {
        if (j == skip_node) continue;
        num += ai * p_area[static_cast<size_t>(j)] * row_i[j];
      }
    }
    return num;
  };

  std::vector<int> nl_init(static_cast<size_t>(P), -1);
  std::vector<int> q_init(static_cast<size_t>(P));
  double iic_num = eval_iic_num_buf(-1, nl_init, q_init, cache_iic_full);

  // Full PC Floyd-Warshall with exact winning-path witness tracking (A17 / CL-09)
  // plus bounded pivot checkpoints (<= 32 MB) to accelerate connector leave-one-out solves.
  std::vector<double> pstar_full = p_dir;
  std::vector<uint8_t> pivot_ever_used(static_cast<size_t>(P), 0);
  const bool track_dep = (P <= 512);
  const size_t dep_words = (static_cast<size_t>(P) + 63ULL) / 64ULL;
  std::vector<uint64_t> dep;
  if (track_dep) {
    dep.assign(static_cast<size_t>(P) * static_cast<size_t>(P) * dep_words, 0ULL);
  }

  // Up to 8 checkpoints spaced across pivots 0..P-1 when total checkpoint memory <= 32 MB
  const bool use_checkpoints = (P >= 16 && static_cast<uint64_t>(P) * static_cast<uint64_t>(P) * 64ULL <= 32ULL * 1024ULL * 1024ULL);
  const int cp_step = use_checkpoints ? std::max(1, P / 8) : P;
  std::vector<int> cp_pivots;
  std::vector<std::vector<double>> cp_mats;
  if (use_checkpoints) {
    cp_pivots.reserve(9);
    cp_mats.reserve(9);
  }

  for (int k = 0; k < P; ++k) {
    if (use_checkpoints && k > 0 && (k % cp_step == 0) && cp_pivots.size() < 8ULL) {
      cp_pivots.push_back(k);
      cp_mats.push_back(pstar_full);
    }
    const double* row_k = pstar_full.data() + static_cast<size_t>(k) * static_cast<size_t>(P);
    const size_t k_word = static_cast<size_t>(k) >> 6;
    const uint64_t k_bit = 1ULL << (k & 63);
    for (int i = 0; i < P; ++i) {
      if (i == k) continue;
      double pik = pstar_full[static_cast<size_t>(i) * static_cast<size_t>(P) + static_cast<size_t>(k)];
      if (pik <= 0.0) continue;
      double* row_i = pstar_full.data() + static_cast<size_t>(i) * static_cast<size_t>(P);
      for (int j = 0; j < P; ++j) {
        if (j == k) continue;
        double cand = pik * row_k[j];
        if (cand > row_i[j]) {
          row_i[j] = cand;
          pivot_ever_used[static_cast<size_t>(k)] = 1;
          if (track_dep) {
            uint64_t* dst_w = dep.data() + (static_cast<size_t>(i) * static_cast<size_t>(P) + static_cast<size_t>(j)) * dep_words;
            const uint64_t* a_w = dep.data() + (static_cast<size_t>(i) * static_cast<size_t>(P) + static_cast<size_t>(k)) * dep_words;
            const uint64_t* b_w = dep.data() + (static_cast<size_t>(k) * static_cast<size_t>(P) + static_cast<size_t>(j)) * dep_words;
            for (size_t w = 0; w < dep_words; ++w) {
              dst_w[w] = a_w[w] | b_w[w];
            }
            dst_w[k_word] |= k_bit;
          }
        }
      }
    }
  }
  double pc_num = sum_pc_mat_ordered(pstar_full, -1);

  // Classify patches that are guaranteed provably non-connectors (0.0 ULP exact):
  // - For P <= 512: exact winning-path derivation bitset (zero epsilon heuristic).
  // - For P > 512: exact pivot_ever_used + (1 - 2*P*eps) normal-number witness guard (A17 / CL-09).
  std::vector<uint8_t> is_pc_connector(static_cast<size_t>(P), 0);
  if (track_dep) {
    std::vector<uint64_t> union_w(dep_words, 0ULL);
    for (int i = 0; i < P; ++i) {
      for (int j = 0; j < P; ++j) {
        if (i == j) continue;
        const uint64_t* d_w = dep.data() + (static_cast<size_t>(i) * static_cast<size_t>(P) + static_cast<size_t>(j)) * dep_words;
        for (size_t w = 0; w < dep_words; ++w) union_w[w] |= d_w[w];
      }
    }
    for (int k = 0; k < P; ++k) {
      is_pc_connector[static_cast<size_t>(k)] = ((union_w[static_cast<size_t>(k) >> 6] >> (k & 63)) & 1ULL) ? 1 : 0;
    }
    // Release witness bitset memory before parallel leave-one-out loop
    std::vector<uint64_t>().swap(dep);
  } else {
    const double eps_margin = 2.0 * static_cast<double>(P) * std::numeric_limits<double>::epsilon();
    const double guard_factor = (eps_margin < 0.25) ? (1.0 - eps_margin) : 0.0;
    const double dmin = std::numeric_limits<double>::min();
    for (int k = 0; k < P; ++k) {
      if (!pivot_ever_used[static_cast<size_t>(k)]) {
        is_pc_connector[static_cast<size_t>(k)] = 0;
        continue;
      }
      if (guard_factor <= 0.0) {
        is_pc_connector[static_cast<size_t>(k)] = 1;
        continue;
      }
      bool maybe_conn = false;
      const double* row_k = pstar_full.data() + static_cast<size_t>(k) * static_cast<size_t>(P);
      for (int i = 0; i < P && !maybe_conn; ++i) {
        if (i == k) continue;
        const double pik = pstar_full[static_cast<size_t>(i) * static_cast<size_t>(P) + static_cast<size_t>(k)];
        if (pik == 0.0) continue;
        const double* row_i = pstar_full.data() + static_cast<size_t>(i) * static_cast<size_t>(P);
        for (int j = 0; j < P; ++j) {
          if (j == k || j == i) continue;
          const double pkj = row_k[j];
          if (pkj == 0.0) continue;
          const double pij = row_i[j];
          if (!(pik >= dmin && pkj >= dmin && pij >= 1e-250 && (pik * pkj) < (pij * guard_factor))) {
            maybe_conn = true;
            break;
          }
        }
      }
      is_pc_connector[static_cast<size_t>(k)] = maybe_conn ? 1 : 0;
    }
  }

  auto eval_pc_skip = [&](int skip_node, std::vector<double>& pstar) -> double {
    // Resume from latest checkpoint saved before pivot <= skip_node (0.0 ULP exact because
    // pivots < skip_node never read row/col skip_node for entries i != skip_node, j != skip_node).
    int start_k = 0;
    int best_cp = -1;
    for (int s = 0; s < static_cast<int>(cp_pivots.size()); ++s) {
      if (cp_pivots[static_cast<size_t>(s)] <= skip_node) {
        best_cp = s;
        start_k = cp_pivots[static_cast<size_t>(s)];
      } else {
        break;
      }
    }
    const std::vector<double>& src_mat = (best_cp >= 0) ? cp_mats[static_cast<size_t>(best_cp)] : p_dir;
    pstar.assign(src_mat.begin(), src_mat.end());

    for (int k = start_k; k < P; ++k) {
      if (k == skip_node) continue;
      const double* row_k = pstar.data() + static_cast<size_t>(k) * static_cast<size_t>(P);
      for (int i = 0; i < P; ++i) {
        if (i == skip_node) continue;
        double pik = pstar[static_cast<size_t>(i) * static_cast<size_t>(P) + static_cast<size_t>(k)];
        if (pik <= 0.0) continue;
        double* row_i = pstar.data() + static_cast<size_t>(i) * static_cast<size_t>(P);
        for (int j = 0; j < P; ++j) {
          if (j == skip_node) continue;
          double cand = pik * row_k[j];
          if (cand > row_i[j]) row_i[j] = cand;
        }
      }
    }
    return sum_pc_mat_ordered(pstar, skip_node);
  };

  double IIC = (AL2 > 0.0) ? (iic_num / AL2) : NA_REAL;
  double PC  = (AL2 > 0.0) ? (pc_num  / AL2) : NA_REAL;

  // Step 4: Leave-one-out dPC, dPCintra, dPCflux, dPCconnector, and dIIC in parallel!
  NumericVector dPC(P, 0.0), dPCintra(P, 0.0), dPCflux(P, 0.0), dPCconn(P, 0.0), dIIC(P, 0.0);
  double* p_dPC      = REAL(dPC);
  double* p_dPCintra = REAL(dPCintra);
  double* p_dPCflux  = REAL(dPCflux);
  double* p_dPCconn  = REAL(dPCconn);
  double* p_dIIC     = REAL(dIIC);
  NumericVector p_area_v(P), p_rc(P), p_cc(P);
  IntegerVector p_id_v(P), p_nc_v(P);
  for (int i = 0; i < P; ++i) {
    p_id_v[i]   = i + 1;
    p_area_v[i] = p_area[static_cast<size_t>(i)];
    p_nc_v[i]   = p_ncell[static_cast<size_t>(i)];
    p_rc[i]     = p_sum_r[static_cast<size_t>(i)] / static_cast<double>(p_ncell[static_cast<size_t>(i)]);
    p_cc[i]     = p_sum_c[static_cast<size_t>(i)] / static_cast<double>(p_ncell[static_cast<size_t>(i)]);
  }

  fc::OmpExceptionGuard omp_err_loo;
#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1 && P > 4)
#endif
  {
    std::vector<double> tmp_ps;
    std::vector<int> nl_loc;
    std::vector<int> q_loc;
    try {
      nl_loc.resize(static_cast<size_t>(P));
      q_loc.resize(static_cast<size_t>(P));
    } catch (...) {
      omp_err_loo.capture();
    }
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
    for (int k = 0; k < P; ++k) {
      if (omp_err_loo.has_error()) continue;
      try {
        double ak = p_area[static_cast<size_t>(k)];
        if (pc_num > 0.0) {
          double intra = 100.0 * (ak * ak) / pc_num;
          double fl_sum = 0.0;
          for (int j = 0; j < P; ++j) {
            if (j == k) continue;
            fl_sum += ak * p_area[static_cast<size_t>(j)] * pstar_full[static_cast<size_t>(k) * static_cast<size_t>(P) + static_cast<size_t>(j)];
          }
          double flux = 100.0 * (2.0 * fl_sum) / pc_num;
          // For provably non-connector k, compute exact O(P^2) ordered re-summation over pstar_full
          // and feed into the identical subtraction/normalization/clamp formula (A17 / CL-09: 0.0 ULP!).
          double pc_minus = is_pc_connector[static_cast<size_t>(k)]
            ? eval_pc_skip(k, tmp_ps)
            : sum_pc_mat_ordered(pstar_full, k);
          double tot_dpc = 100.0 * (pc_num - pc_minus) / pc_num;
          p_dPC[k]      = tot_dpc;
          p_dPCintra[k] = intra;
          p_dPCflux[k]  = flux;
          p_dPCconn[k]  = std::max(0.0, tot_dpc - intra - flux);
        }
        if (iic_num > 0.0) {
          double iic_minus = 0.0;
          if (cache_iic_full && adj[static_cast<size_t>(k)].size() <= 1ULL) {
            for (int i = 0; i < P; ++i) {
              if (i == k) continue;
              double ai = p_area[static_cast<size_t>(i)];
              const int* hrow = iic_full_hops.data() + static_cast<size_t>(i) * static_cast<size_t>(P);
              for (int j = 0; j < P; ++j) {
                if (j == k) continue;
                int h = hrow[j];
                if (h >= 0) iic_minus += (ai * p_area[static_cast<size_t>(j)]) / static_cast<double>(1 + h);
              }
            }
          } else {
            iic_minus = eval_iic_num_buf(k, nl_loc, q_loc, false);
          }
          p_dIIC[k] = 100.0 * (iic_num - iic_minus) / iic_num;
        }
      } catch (...) {
        omp_err_loo.capture();
      }
    }
  }
  omp_err_loo.rethrow_if_error();

  DataFrame patches = DataFrame::create(
    _["patch_id"]     = p_id_v,
    _["n_cells"]      = p_nc_v,
    _["area"]         = p_area_v,
    _["centroid_row"] = p_rc,
    _["centroid_col"] = p_cc,
    _["dIIC"]         = dIIC,
    _["dPC"]          = dPC,
    _["dPCintra"]     = dPCintra,
    _["dPCflux"]      = dPCflux,
    _["dPCconnector"] = dPCconn,
    _["stringsAsFactors"] = false
  );

  return List::create(
    _["n_patches"]     = P,
    _["IIC"]           = IIC,
    _["PC"]            = PC,
    _["patch_id_grid"] = patch_id_grid,
    _["patches"]       = patches,
    _["dist_mat"]      = dist_mat
  );
}
