#include <Rcpp.h>
#include "fc_named_result.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <queue>
#include <tuple>
#include <utility>
#include <vector>
#include "fc_omp_guard.h"
#include "fc_path_frontier.h"

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace fcv2 {

static constexpr double EARTH_R_KM = 6371.0088;
static constexpr double PI_VAL     = 3.14159265358979323846;
static constexpr double RAD_FACTOR = PI_VAL / 180.0;
static constexpr double DEG_FACTOR = 180.0 / PI_VAL;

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

struct ClimBucketKey {
  int64_t k[4];
  int nd;
  bool operator==(const ClimBucketKey& o) const noexcept {
    for (int i = 0; i < nd; ++i) {
      if (k[i] != o.k[i]) return false;
    }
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

struct GeoKey {
  int64_t gx, gy;
  bool operator==(const GeoKey& o) const noexcept { return gx == o.gx && gy == o.gy; }
};

struct FlatGeoHash {
  std::vector<GeoKey> keys;
  std::vector<int32_t> vals;
  std::vector<uint8_t> used;
  size_t mask = 0;
  size_t count = 0;

  static inline uint64_t hash_key(const GeoKey& g) noexcept {
    uint64_t h = 14695981039346656037ULL;
    uint64_t a = static_cast<uint64_t>(g.gx);
    a ^= a >> 30; a *= 0xBF58476D1CE4E5B9ULL;
    h ^= a; h *= 1099511628211ULL;
    uint64_t b = static_cast<uint64_t>(g.gy);
    b ^= b >> 30; b *= 0x94D049BB133111EBULL;
    h ^= b; h *= 1099511628211ULL;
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
    std::vector<GeoKey> nk(ncap);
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

  int32_t find_or_insert(const GeoKey& k, int32_t next_id) {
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

  inline int32_t find(const GeoKey& k) const noexcept {
    size_t pos = static_cast<size_t>(hash_key(k)) & mask;
    for (;;) {
      if (!used[pos]) return -1;
      if (keys[pos] == k) return vals[pos];
      pos = (pos + 1ULL) & mask;
    }
  }
};

// Climate dissimilarity helper:
// metric_code == 0 (box): max_d (|a[d] - b[d]| / tol[d]); match iff <= 1.0
// metric_code == 1 (L2):  sqrt(sum_d (a[d] - b[d])^2); match iff <= tol[0]
static inline bool clim_match_row(const double* a, const double* b, const double* tv,
                                  int D, int metric_code, double l2_tol2) noexcept {
  if (metric_code == 0) {
    for (int d = 0; d < D; ++d) {
      if (std::abs(a[d] - b[d]) > tv[d]) return false;
    }
    return true;
  }
  double s2 = 0.0;
  for (int d = 0; d < D; ++d) {
    double diff = a[d] - b[d];
    s2 += diff * diff;
    if (s2 > l2_tol2) return false;
  }
  return true;
}

static inline double clim_dist_row(const double* a, const double* b, const double* tv,
                                   int D, int metric_code) noexcept {
  if (metric_code == 0) {
    double mx = 0.0;
    for (int d = 0; d < D; ++d) {
      double r = std::abs(a[d] - b[d]) / tv[d];
      if (r > mx) mx = r;
    }
    return mx;
  }
  double s2 = 0.0;
  for (int d = 0; d < D; ++d) {
    double diff = a[d] - b[d];
    s2 += diff * diff;
  }
  return std::sqrt(s2);
}

static inline double clim_dist_colmajor(const double* mat, size_t N, size_t cell_idx,
                                        const double* ref, const double* tv,
                                        int D, int metric_code) noexcept {
  if (metric_code == 0) {
    double mx = 0.0;
    for (int d = 0; d < D; ++d) {
      double r = std::abs(mat[static_cast<size_t>(d) * N + cell_idx] - ref[d]) / tv[d];
      if (r > mx) mx = r;
    }
    return mx;
  }
  double s2 = 0.0;
  for (int d = 0; d < D; ++d) {
    double diff = mat[static_cast<size_t>(d) * N + cell_idx] - ref[d];
    s2 += diff * diff;
  }
  return std::sqrt(s2);
}

static inline bool clim_match_colmajor(const double* mat, size_t N, size_t cell_idx,
                                       const double* ref, const double* tv,
                                       int D, int metric_code, double l2_tol2) noexcept {
  if (metric_code == 0) {
    for (int d = 0; d < D; ++d) {
      if (std::abs(mat[static_cast<size_t>(d) * N + cell_idx] - ref[d]) > tv[d]) return false;
    }
    return true;
  }
  double s2 = 0.0;
  for (int d = 0; d < D; ++d) {
    double diff = mat[static_cast<size_t>(d) * N + cell_idx] - ref[d];
    s2 += diff * diff;
    if (s2 > l2_tol2) return false;
  }
  return true;
}



} // namespace fcv2

// 1. C++17 OpenMP Multivariate Analogue Climate Velocity v2
// Supports box (L_inf) and L2 (Euclidean / Cholesky-whitened Mahalanobis / pre-inverted Sigma),
// forward or backward bearing convention, and exact radius-constrained analog_count + min_clim_dist.
// [[Rcpp::export(rng = false)]]
List vocc_analogue_v2_cpp(NumericMatrix q_mat,
                          NumericMatrix t_mat,
                          NumericVector qx,
                          NumericVector qy,
                          NumericVector tx,
                          NumericVector ty,
                          NumericVector tol,
                          int metric_code = 0,
                          bool reverse_bearing = false,
                          double dt_yr = 50.0,
                          bool is_lonlat = false,
                          double max_dist_km = 1e9,
                          bool compute_availability = false,
                          int n_threads = 1,
                          bool allow_quadratic = false) {
  const int Nq = q_mat.nrow();
  const int Nt = t_mat.nrow();
  const int D  = q_mat.ncol();
  if (t_mat.ncol() != D || qx.size() != Nq || qy.size() != Nq ||
      tx.size() != Nt || ty.size() != Nt || tol.size() != D) {
    stop("Dimension mismatch in `vocc_analogue_v2_cpp`.");
  }
  if (metric_code != 0 && metric_code != 1) {
    stop("`metric_code` must be 0 (box) or 1 (L2).");
  }

  const double* qm = REAL(q_mat);
  const double* tm = REAL(t_mat);
  const double* pqx = REAL(qx);
  const double* pqy = REAL(qy);
  const double* ptx = REAL(tx);
  const double* pty = REAL(ty);
  const double* tv  = REAL(tol);
  const double l2_tol  = tv[0];
  const double l2_tol2 = l2_tol * l2_tol;

  // Select up to 3 highest-spread dimensions for exact 3^nd climate bucket indexing
  const int nd = std::min(3, D);
  std::vector<int> key_dims(static_cast<size_t>(nd));
  if (D <= 3) {
    for (int d = 0; d < D; ++d) key_dims[static_cast<size_t>(d)] = d;
  } else {
    std::vector<std::pair<double, int>> spr(static_cast<size_t>(D));
    for (int d = 0; d < D; ++d) {
      double mn = std::numeric_limits<double>::infinity();
      double mx = -std::numeric_limits<double>::infinity();
      const double* col = tm + static_cast<size_t>(d) * static_cast<size_t>(Nt);
      for (int i = 0; i < Nt; ++i) {
        if (std::isfinite(col[i])) {
          if (col[i] < mn) mn = col[i];
          if (col[i] > mx) mx = col[i];
        }
      }
      double bw = (metric_code == 0) ? tv[d] : l2_tol;
      spr[static_cast<size_t>(d)] = { (mx - mn) / std::max(1e-12, bw), d };
    }
    std::sort(spr.begin(), spr.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
    for (int k = 0; k < nd; ++k) key_dims[static_cast<size_t>(k)] = spr[static_cast<size_t>(k)].second;
  }

  // Filter finite target cells & insert into climate-bucket CSR index
  std::vector<int> t_valid;
  t_valid.reserve(static_cast<size_t>(Nt));
  std::vector<int32_t> t_bid;
  t_bid.reserve(static_cast<size_t>(Nt));
  fcv2::FlatClimHash hmap;
  hmap.init(std::min<size_t>(static_cast<size_t>(Nt), 16384ULL));
  int32_t n_buckets = 0;

  double max_abs_lat = 0.0;
  double min_lon = std::numeric_limits<double>::infinity();
  double max_lon = -std::numeric_limits<double>::infinity();

  for (int j = 0; j < Nt; ++j) {
    if (!std::isfinite(ptx[j]) || !std::isfinite(pty[j])) continue;
    bool ok = true;
    for (int d = 0; d < D; ++d) {
      if (!std::isfinite(tm[static_cast<size_t>(d) * static_cast<size_t>(Nt) + static_cast<size_t>(j)])) {
        ok = false; break;
      }
    }
    if (!ok) continue;
    if (is_lonlat) {
      double al = std::abs(pty[j]);
      if (al > max_abs_lat) max_abs_lat = al;
      if (ptx[j] < min_lon) min_lon = ptx[j];
      if (ptx[j] > max_lon) max_lon = ptx[j];
    }
    fcv2::ClimBucketKey key{};
    key.nd = nd;
    for (int k = 0; k < nd; ++k) {
      int d = key_dims[static_cast<size_t>(k)];
      double bw = (metric_code == 0) ? tv[d] : l2_tol;
      key.k[k] = static_cast<int64_t>(std::floor(tm[static_cast<size_t>(d) * static_cast<size_t>(Nt) + static_cast<size_t>(j)] / bw));
    }
    int32_t bid = hmap.find_or_insert(key, n_buckets);
    if (bid == n_buckets) ++n_buckets;
    t_valid.push_back(j);
    t_bid.push_back(bid);
  }

  const size_t nf = t_valid.size();
  std::vector<int> b_off(static_cast<size_t>(n_buckets) + 1ULL, 0);
  for (size_t i = 0; i < nf; ++i) b_off[static_cast<size_t>(t_bid[i]) + 1ULL]++;
  for (int b = 1; b <= n_buckets; ++b) b_off[static_cast<size_t>(b)] += b_off[static_cast<size_t>(b - 1)];
  std::vector<int> b_cur = b_off;
  std::vector<int> csr_j(nf);
  for (size_t i = 0; i < nf; ++i) {
    csr_j[static_cast<size_t>(b_cur[static_cast<size_t>(t_bid[i])]++)] = t_valid[i];
  }

  std::vector<double> csr_tval(nf * static_cast<size_t>(D));
  std::vector<double> csr_tx(nf), csr_ty(nf);
  for (size_t p = 0; p < nf; ++p) {
    int j = csr_j[p];
    csr_tx[p] = ptx[j];
    csr_ty[p] = pty[j];
    for (int d = 0; d < D; ++d) {
      csr_tval[p * static_cast<size_t>(D) + static_cast<size_t>(d)] =
        tm[static_cast<size_t>(d) * static_cast<size_t>(Nt) + static_cast<size_t>(j)];
    }
  }

  // Optional exact 2D geographic grid index for radius-constrained analog_count & min_clim_dist
  bool use_geo_hash = false;
  double geo_wx = 1.0, geo_wy = 1.0;
  fcv2::FlatGeoHash gmap;
  std::vector<int> g_off;
  std::vector<int> g_csr_j;
  std::vector<double> g_csr_tx, g_csr_ty, g_csr_tval;

  const bool dense_climate = nf > 0 && static_cast<double>(nf) / n_buckets >= 32.0;
  if ((compute_availability || dense_climate) && nf > 0 && max_dist_km < 1e9) {
    // Also check query latitudes for safe lonlat bounding box
    for (int i = 0; i < Nq; ++i) {
      if (std::isfinite(pqx[i]) && std::isfinite(pqy[i]) && is_lonlat) {
        double al = std::abs(pqy[i]);
        if (al > max_abs_lat) max_abs_lat = al;
        if (pqx[i] < min_lon) min_lon = pqx[i];
        if (pqx[i] > max_lon) max_lon = pqx[i];
      }
    }
    if (!is_lonlat) {
      use_geo_hash = true;
      geo_wx = std::max(1.0, max_dist_km * 1000.0);
      geo_wy = geo_wx;
    } else if (max_abs_lat < 90.0 && (max_lon - min_lon) <= 180.0) {
      const double angle = max_dist_km / fcv2::EARTH_R_KM;
      const double lon_bound = std::sin(0.5 * angle) / std::cos(max_abs_lat * fcv2::RAD_FACTOR);
      if (angle < fcv2::PI_VAL && lon_bound < 1.0) {
        use_geo_hash = true;
        geo_wy = std::max(1e-6, 1.02 * angle * fcv2::DEG_FACTOR);
        geo_wx = std::max(1e-6, 2.04 * std::asin(lon_bound) * fcv2::DEG_FACTOR);
      }
    }
    if (use_geo_hash) {
      std::vector<int32_t> t_gid(nf);
      gmap.init(std::min<size_t>(nf, 16384ULL));
      int32_t ng = 0;
      for (size_t i = 0; i < nf; ++i) {
        int j = t_valid[i];
        fcv2::GeoKey gk{
          static_cast<int64_t>(std::floor(ptx[j] / geo_wx)),
          static_cast<int64_t>(std::floor(pty[j] / geo_wy))
        };
        int32_t gid = gmap.find_or_insert(gk, ng);
        if (gid == ng) ++ng;
        t_gid[i] = gid;
      }
      g_off.assign(static_cast<size_t>(ng) + 1ULL, 0);
      for (size_t i = 0; i < nf; ++i) g_off[static_cast<size_t>(t_gid[i]) + 1ULL]++;
      for (int g = 1; g <= ng; ++g) g_off[static_cast<size_t>(g)] += g_off[static_cast<size_t>(g - 1)];
      std::vector<int> g_cur = g_off;
      g_csr_j.resize(nf);
      for (size_t i = 0; i < nf; ++i) {
        g_csr_j[static_cast<size_t>(g_cur[static_cast<size_t>(t_gid[i])]++)] = t_valid[i];
      }
      g_csr_tx.resize(nf); g_csr_ty.resize(nf);
      g_csr_tval.resize(nf * static_cast<size_t>(D));
      for (size_t p = 0; p < nf; ++p) {
        int j = g_csr_j[p];
        g_csr_tx[p] = ptx[j]; g_csr_ty[p] = pty[j];
        for (int d = 0; d < D; ++d) {
          g_csr_tval[p * static_cast<size_t>(D) + static_cast<size_t>(d)] =
            tm[static_cast<size_t>(d) * static_cast<size_t>(Nt) + static_cast<size_t>(j)];
        }
      }
    }
  }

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

  const auto visit_geo_buckets = [&](double x, double y, auto&& visit) {
    const auto gx = static_cast<int64_t>(std::floor(x / geo_wx));
    const auto gy = static_cast<int64_t>(std::floor(y / geo_wy));
    for (int ox = -1; ox <= 1; ++ox) {
      for (int oy = -1; oy <= 1; ++oy) {
        const int32_t id = gmap.find(fcv2::GeoKey{gx + ox, gy + oy});
        if (id >= 0) visit(g_off[id], g_off[id + 1]);
      }
    }
  };
  const auto visit_climate_buckets = [&](const double* climate, auto&& visit) {
    fcv2::ClimBucketKey key{};
    key.nd = nd;
    for (int k = 0; k < nd; ++k) {
      const int d = key_dims[k];
      const double width = (metric_code == 0) ? tv[d] : l2_tol;
      key.k[k] = static_cast<int64_t>(std::floor(climate[d] / width));
    }
    for (int o = 0; o < n_off; ++o) {
      fcv2::ClimBucketKey nearest = key;
      for (int k = 0; k < nd; ++k) nearest.k[k] += offs[o * nd + k];
      const int32_t id = hmap.find(nearest);
      if (id >= 0) visit(b_off[id], b_off[id + 1]);
    }
  };
  std::vector<uint8_t> geo_for_query(Nq);
  std::vector<double> query_climate(D);
  uint64_t candidate_pairs = 0;
  for (int i = 0; i < Nq; ++i) {
    if (!std::isfinite(pqx[i]) || !std::isfinite(pqy[i])) continue;
    bool valid = true;
    for (int d = 0; d < D; ++d) {
      query_climate[d] = qm[static_cast<size_t>(d) * Nq + i];
      if (!std::isfinite(query_climate[d])) valid = false;
    }
    if (!valid) continue;
    uint64_t geographic = 0, climatic = 0;
    if (use_geo_hash) {
      visit_geo_buckets(pqx[i], pqy[i], [&](int first, int last) { geographic += last - first; });
    } else {
      geographic = nf;
    }
    if (!compute_availability) {
      visit_climate_buckets(query_climate.data(), [&](int first, int last) { climatic += last - first; });
    }
    geo_for_query[i] = use_geo_hash && (compute_availability || geographic < climatic);
    candidate_pairs += (compute_availability || geo_for_query[i]) ? geographic : climatic;
  }
  constexpr uint64_t max_candidates = 100000000ULL;
  if (!allow_quadratic && candidate_pairs > max_candidates) {
    stop("Analogue search has %.0f candidate pairs after indexing. Narrow the radius or opt in with `allow_quadratic = TRUE`.",
         static_cast<double>(candidate_pairs));
  }

  NumericVector dist_km(Nq, NA_REAL), vel_km_yr(Nq, NA_REAL), bearing_v(Nq, NA_REAL);
  IntegerVector match_id(Nq, NA_INTEGER);
  LogicalVector no_an(Nq, NA_LOGICAL);
  IntegerVector an_cnt(compute_availability ? Nq : 0, NA_INTEGER);
  NumericVector min_cd(compute_availability ? Nq : 0, NA_REAL);

  double* dk = REAL(dist_km);
  double* vk = REAL(vel_km_yr);
  double* br = REAL(bearing_v);
  int* mid = INTEGER(match_id);
  int* na_p = LOGICAL(no_an);
  int* ac_p = compute_availability ? INTEGER(an_cnt) : nullptr;
  double* mc_p = compute_availability ? REAL(min_cd) : nullptr;

#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif
  const double max_d_m = max_dist_km * 1000.0;

  fc::OmpExceptionGuard guard;
#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1 && Nq >= 128)
#endif
  {
    std::optional<std::vector<double>> scratch;
    try {
      scratch.emplace(static_cast<size_t>(D));
    } catch (...) {
      guard.capture();
    }
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 64)
#endif
    for (int i = 0; i < Nq; ++i) {
      if (!scratch || guard.has_error()) continue;
      try {
        auto& cq = *scratch;
        if (!std::isfinite(pqx[i]) || !std::isfinite(pqy[i])) continue;
        bool ok = true;
        for (int d = 0; d < D; ++d) {
          double v = qm[static_cast<size_t>(d) * static_cast<size_t>(Nq) + static_cast<size_t>(i)];
          if (!std::isfinite(v)) { ok = false; break; }
          cq[static_cast<size_t>(d)] = v;
        }
        if (!ok) continue;

        const double xi = pqx[i], yi = pqy[i];
        double best_d = is_lonlat ? max_dist_km : max_d_m;
        int best_j = -1;

        if (!compute_availability) {
          const bool geo = geo_for_query[i];
          const auto& cells = geo ? g_csr_j : csr_j;
          const auto& x = geo ? g_csr_tx : csr_tx;
          const auto& y = geo ? g_csr_ty : csr_ty;
          const auto& climate = geo ? g_csr_tval : csr_tval;
          const auto scan = [&](int first, int last) {
            for (int p = first; p < last; ++p) {
              const double* fv = climate.data() + static_cast<size_t>(p) * static_cast<size_t>(D);
              if (!fcv2::clim_match_row(fv, cq.data(), tv, D, metric_code, l2_tol2)) continue;
              if (!is_lonlat) {
                double dx = x[p] - xi;
                if (std::abs(dx) > best_d) continue;
                double dy = y[p] - yi;
                if (std::abs(dy) > best_d) continue;
                double dm = std::hypot(dx, dy);
                if (dm < best_d || (dm == best_d && (best_j < 0 || cells[p] < best_j))) {
                  best_d = dm;
                  best_j = cells[p];
                }
              } else {
                double dkm = fcv2::haversine_km(xi, yi, x[p], y[p]);
                if (dkm < best_d || (dkm == best_d && (best_j < 0 || cells[p] < best_j))) {
                  best_d = dkm;
                  best_j = cells[p];
                }
              }
            }
          };
          if (geo) visit_geo_buckets(xi, yi, scan);
          else visit_climate_buckets(cq.data(), scan);
        } else {
          // Exact sweep within max_dist_km: computes nearest analogue, analog_count, and min_clim_dist simultaneously!
          int cnt_loc = 0;
          double min_cd_loc = std::numeric_limits<double>::infinity();
          const double max_d_check = is_lonlat ? max_dist_km : max_d_m;

          auto eval_cand = [&](int cand_j, double cx, double cy, const double* fv) {
            double gd;
            if (!is_lonlat) {
              double dx = cx - xi;
              if (std::abs(dx) > max_d_check) return;
              double dy = cy - yi;
              if (std::abs(dy) > max_d_check) return;
              gd = std::hypot(dx, dy);
              if (gd > max_d_check) return;
            } else {
              gd = fcv2::haversine_km(xi, yi, cx, cy);
              if (gd > max_d_check) return;
            }
            double cd = fcv2::clim_dist_row(fv, cq.data(), tv, D, metric_code);
            if (cd < min_cd_loc) min_cd_loc = cd;
            bool is_m = (metric_code == 0) ? (cd <= 1.0) : (cd <= l2_tol);
            if (is_m) {
              ++cnt_loc;
              if (gd < best_d || (gd == best_d && (best_j < 0 || cand_j < best_j))) {
                best_d = gd;
                best_j = cand_j;
              }
            }
          };

          if (use_geo_hash) {
            visit_geo_buckets(xi, yi, [&](int first, int last) {
              for (int p = first; p < last; ++p) {
                eval_cand(g_csr_j[p], g_csr_tx[p], g_csr_ty[p],
                          g_csr_tval.data() + static_cast<size_t>(p) * D);
              }
            });
          } else {
            for (size_t p = 0; p < nf; ++p) {
              eval_cand(csr_j[p], csr_tx[p], csr_ty[p], csr_tval.data() + p * static_cast<size_t>(D));
            }
          }
          ac_p[i] = cnt_loc;
          if (std::isfinite(min_cd_loc)) mc_p[i] = min_cd_loc;
        }

        if (best_j < 0) {
          na_p[i] = TRUE;
        } else {
          na_p[i] = FALSE;
          double d_km = is_lonlat ? best_d : (best_d / 1000.0);
          dk[i]  = d_km;
          vk[i]  = d_km / dt_yr;
          mid[i] = best_j + 1;
          br[i]  = reverse_bearing
                     ? fcv2::bearing_deg_2d(ptx[best_j], pty[best_j], xi, yi, is_lonlat)
                     : fcv2::bearing_deg_2d(xi, yi, ptx[best_j], pty[best_j], is_lonlat);
        }
      } catch (...) {
        guard.capture();
      }
    }
  }
  guard.rethrow_if_error();

  fc::NamedResult out(List::create(
    _["dist_km"]        = dist_km,
    _["velocity_km_yr"] = vel_km_yr,
    _["bearing_deg"]    = bearing_v,
    _["match_cell"]     = match_id,
    _["candidate_pairs"] = static_cast<double>(candidate_pairs),
    _["geographic_queries"] = std::count(geo_for_query.begin(), geo_for_query.end(), 1),
    _["no_analogue"]    = no_an
  ), compute_availability ? 2 : 0);
  if (compute_availability) {
    out.add("analog_count", an_cnt);
    out.add("min_clim_dist", min_cd);
  }
  return out.finish();
}

// 2. C++17 OpenMP Barrier-Aware Climate Analogue & Minimum Cumulative Exposure (MCE)
// mode_mce == false: barrier-aware path-distance analogue velocity (R = resistance or 1.0 on land, NA on barriers)
// mode_mce == true:  Dobrowski & Parks (2016) MCE + optional McGuire et al. (2016) warm_penalty & resistance
// Supports BOTH binned multi-source Dijkstra (exact_per_cell = false) and O(1)-reset bounded per-cell Dijkstra (exact_per_cell = true).
// [[Rcpp::export(rng = false)]]
List vocc_barrier_mce_cpp(NumericMatrix q_mat,
                          NumericMatrix t_mat,
                          NumericMatrix trav_mat,
                          NumericVector thermal_trav,
                          NumericVector res_grid,
                          int H, int W,
                          NumericVector dx_row_m,
                          double dy_m,
                          NumericVector tol,
                          NumericVector bin_tol,
                          int metric_code = 0,
                          bool mode_mce = true,
                          bool exact_per_cell = false,
                          bool is_backward = false,
                          double dt_yr = 50.0,
                          double max_cost = 1e18,
                          double max_dist_km = 1e9,
                          double base_step_cost = 1e-6,
                          double warm_penalty = 0.0,
                          double sd_thermal = 1.0,
                          int n_threads = 1) {
  if (H <= 0 || W <= 0) stop("`H` and `W` must be positive.");
  const size_t N = static_cast<size_t>(H) * static_cast<size_t>(W);
  const int D = q_mat.ncol();
  if (static_cast<size_t>(q_mat.nrow()) != N || static_cast<size_t>(t_mat.nrow()) != N ||
      static_cast<size_t>(trav_mat.nrow()) != N || t_mat.ncol() != D || trav_mat.ncol() != D ||
      static_cast<size_t>(res_grid.size()) != N || static_cast<size_t>(dx_row_m.size()) != static_cast<size_t>(H) ||
      tol.size() != D || bin_tol.size() != D) {
    stop("Dimension mismatch in `vocc_barrier_mce_cpp`.");
  }
  const bool use_warm = (mode_mce && warm_penalty > 0.0 && static_cast<size_t>(thermal_trav.size()) == N && sd_thermal > 0.0);

  const double* qm = REAL(q_mat);
  const double* tm = REAL(t_mat);
  const double* xm = REAL(trav_mat);
  const double* th = use_warm ? REAL(thermal_trav) : nullptr;
  const double* rg = REAL(res_grid);
  const double* dxr = REAL(dx_row_m);
  const double* tv = REAL(tol);
  const double* bv = REAL(bin_tol);
  const double l2_tol  = tv[0];
  const double l2_tol2 = l2_tol * l2_tol;
  const double dy_km   = dy_m / 1000.0;
  const double inv_sdt = (sd_thermal > 0.0) ? (1.0 / sd_thermal) : 0.0;

  // Identify passable cells and valid query/target cells
  std::vector<uint8_t> passable(N, 0), q_ok(N, 0), t_ok(N, 0);
  std::vector<size_t> t_valid_idx;
  t_valid_idx.reserve(N);
  std::vector<size_t> q_valid_idx;
  q_valid_idx.reserve(N);

  for (size_t i = 0; i < N; ++i) {
    if (!std::isfinite(rg[i]) || rg[i] <= 0.0) continue;
    bool tok_trav = true;
    for (int d = 0; d < D; ++d) {
      if (!std::isfinite(xm[static_cast<size_t>(d) * N + i])) { tok_trav = false; break; }
    }
    if (mode_mce && !tok_trav) continue;
    if (use_warm && !std::isfinite(th[i])) continue;
    passable[i] = 1;

    bool qo = true;
    for (int d = 0; d < D; ++d) {
      if (!std::isfinite(qm[static_cast<size_t>(d) * N + i])) { qo = false; break; }
    }
    if (qo) { q_ok[i] = 1; q_valid_idx.push_back(i); }

    bool to = true;
    for (int d = 0; d < D; ++d) {
      if (!std::isfinite(tm[static_cast<size_t>(d) * N + i])) { to = false; break; }
    }
    if (to) { t_ok[i] = 1; t_valid_idx.push_back(i); }
  }

  // Row-major target climate cache for fast matching
  const size_t n_tv = t_valid_idx.size();
  std::vector<double> t_rm(n_tv * static_cast<size_t>(D));
  for (size_t p = 0; p < n_tv; ++p) {
    size_t idx = t_valid_idx[p];
    for (int d = 0; d < D; ++d) {
      t_rm[p * static_cast<size_t>(D) + static_cast<size_t>(d)] = tm[static_cast<size_t>(d) * N + idx];
    }
  }

  NumericVector out_cost(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector out_dist(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector out_vel(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector out_mean_exp(static_cast<R_xlen_t>(N), NA_REAL);
  LogicalVector out_no_an(static_cast<R_xlen_t>(N), NA_LOGICAL);
  LogicalVector out_approximate(static_cast<R_xlen_t>(N), NA_LOGICAL);

  double* p_cost = REAL(out_cost);
  double* p_dist = REAL(out_dist);
  double* p_vel  = REAL(out_vel);
  double* p_mexp = REAL(out_mean_exp);
  int*    p_na   = LOGICAL(out_no_an);
  int* p_approximate = LOGICAL(out_approximate);

  static constexpr int dr[8] = {-1, -1, -1,  0, 0,  1, 1, 1};
  static constexpr int dc[8] = {-1,  0,  1, -1, 1, -1, 0, 1};
  const int64_t W64 = static_cast<int64_t>(W);
  const double INF = std::numeric_limits<double>::infinity();

#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif


  std::vector<double> dx_km(H), diag_km(H);
  for (int row = 0; row < H; ++row) {
    dx_km[row] = dxr[row] / 1000.0;
    if (row > 0) diag_km[row] = std::hypot(0.5 * (dxr[row - 1] + dxr[row]) / 1000.0, dy_km);
  }
  const double max_step = std::max({dy_km, *std::max_element(dx_km.begin(), dx_km.end()),
                                    *std::max_element(diag_km.begin(), diag_km.end())});
  const bool bounded = max_dist_km < static_cast<double>(N - 1) * max_step;
  const auto step_distance = [&](int row, int neighbour, int column_step) {
    if (row == neighbour) return dx_km[row];
    if (column_step == 0) return dy_km;
    return diag_km[std::max(row, neighbour)];
  };

  const auto exact_query = [&](size_t src, fcv2::PathFrontier& frontier, std::vector<double>& c0) {
    for (int d = 0; d < D; ++d) c0[static_cast<size_t>(d)] = qm[static_cast<size_t>(d) * N + src];

    // Local zero-distance self-match shortcut
    if (t_ok[src] && fcv2::clim_match_colmajor(tm, N, src, c0.data(), tv, D, metric_code, l2_tol2)) {
      p_cost[src] = 0.0;
      p_dist[src] = 0.0;
      p_vel[src]  = 0.0;
      p_mexp[src] = 0.0;
      p_na[src]   = FALSE;
      p_approximate[src] = FALSE;
      return;
    }

    frontier.reset();
    frontier.offer(src, 0.0, 0.0);

    double found_cost = INF;
    double found_km   = INF;

    size_t u;
    double cu, length;
    while (frontier.pop(u, cu, length)) {
      const auto u64 = static_cast<int64_t>(u);
      if (cu > max_cost) break;

      if (t_ok[u] && fcv2::clim_match_colmajor(tm, N, u, c0.data(), tv, D, metric_code, l2_tol2)) {
        found_cost = cu;
        found_km   = length;
        break;
      }

      int64_t r = u64 / W64;
      int64_t c = u64 - r * W64;
      double ru = rg[u];
      double du_clim = mode_mce ? fcv2::clim_dist_colmajor(xm, N, u, c0.data(), tv, D, metric_code) : 0.0;

      for (int k = 0; k < 8; ++k) {
        int64_t nr = r + dr[k];
        int64_t nc = c + dc[k];
        if (nr < 0 || nr >= H || nc < 0 || nc >= W) continue;
        int64_t v64 = nr * W64 + nc;
        size_t v = static_cast<size_t>(v64);
        if (!passable[v]) continue;

        const double step_km = step_distance(r, nr, dc[k]);
        const double n_km = length + step_km;
        if (n_km > max_dist_km) continue;

        double r_avg = 0.5 * (ru + rg[v]);
        double step_c;
        if (!mode_mce) {
          step_c = r_avg * step_km;
        } else {
          double dv_clim = fcv2::clim_dist_colmajor(xm, N, v, c0.data(), tv, D, metric_code);
          double mult_w = 1.0;
          if (use_warm) {
            // Physical traversal direction: forward u -> v; backward v -> u
            double dT = is_backward ? (th[u] - th[v]) : (th[v] - th[u]);
            if (dT > 0.0) mult_w += warm_penalty * (dT * inv_sdt);
          }
          step_c = (0.5 * (du_clim + dv_clim) + base_step_cost) * r_avg * mult_w * step_km;
        }
        double n_cost = cu + step_c;
        if (n_cost > max_cost) continue;

        frontier.offer(v, n_cost, n_km);
      }
    }

    if (std::isfinite(found_cost)) {
      p_cost[src] = found_cost;
      p_dist[src] = found_km;
      p_vel[src]  = found_km / dt_yr;
      p_mexp[src] = (found_km > 1e-12) ? (found_cost / found_km) : 0.0;
      p_na[src]   = FALSE;
      p_approximate[src] = FALSE;
    } else {
      p_na[src] = TRUE;
    }
  };

  if (exact_per_cell) {
    // O(1)-reset stamped bounded Dijkstra per query cell (100% exact & 1T == NT deterministic!)
    const size_t n_qv = q_valid_idx.size();
    fc::OmpExceptionGuard guard;
#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1 && n_qv >= 32)
#endif
    {
      struct Scratch {
        Scratch(size_t cells, bool bounded_path, int dimensions)
          : frontier(cells, bounded_path), c0(static_cast<size_t>(dimensions)) {}

        fcv2::PathFrontier frontier;
        std::vector<double> c0;
      };
      std::optional<Scratch> scratch;
      try {
        scratch.emplace(N, bounded, D);
      } catch (...) {
        guard.capture();
      }

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
      for (int64_t qi = 0; qi < static_cast<int64_t>(n_qv); ++qi) {
        if (!scratch || guard.has_error()) continue;
        try {
          auto& [frontier, c0] = *scratch;
          exact_query(q_valid_idx[static_cast<size_t>(qi)], frontier, c0);
        } catch (...) {
          guard.capture();
        }
      }
    }
    guard.rethrow_if_error();
  } else {
    std::vector<uint8_t> needs_exact(N, 0);
    // Binned multi-source Dijkstra (Dobrowski & Parks 2016 algorithm; fast at national 1-km scale & 1T == NT deterministic!)
    const int nd = std::min(4, D);
    std::vector<int> key_dims(static_cast<size_t>(nd));
    if (D <= 4) {
      for (int d = 0; d < D; ++d) key_dims[static_cast<size_t>(d)] = d;
    } else {
      std::vector<std::pair<double, int>> spr(static_cast<size_t>(D));
      for (int d = 0; d < D; ++d) {
        double mn = INF, mx = -INF;
        const double* col = qm + static_cast<size_t>(d) * N;
        for (size_t idx : q_valid_idx) {
          if (col[idx] < mn) mn = col[idx];
          if (col[idx] > mx) mx = col[idx];
        }
        spr[static_cast<size_t>(d)] = { (mx - mn) / std::max(1e-12, bv[d]), d };
      }
      std::sort(spr.begin(), spr.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
      for (int k = 0; k < nd; ++k) key_dims[static_cast<size_t>(k)] = spr[static_cast<size_t>(k)].second;
    }

    fcv2::FlatClimHash qmap;
    qmap.init(std::min<size_t>(q_valid_idx.size(), 16384ULL));
    int32_t n_bins = 0;
    std::vector<int32_t> q_bin_id(q_valid_idx.size());

    for (size_t qi = 0; qi < q_valid_idx.size(); ++qi) {
      size_t idx = q_valid_idx[qi];
      fcv2::ClimBucketKey key{};
      key.nd = nd;
      for (int k = 0; k < nd; ++k) {
        int d = key_dims[static_cast<size_t>(k)];
        key.k[k] = static_cast<int64_t>(std::floor(qm[static_cast<size_t>(d) * N + idx] / bv[d]));
      }
      int32_t bid = qmap.find_or_insert(key, n_bins);
      if (bid == n_bins) ++n_bins;
      q_bin_id[qi] = bid;
    }

    // CSR list of query cells per bin + exact bin centroid across all D variables
    std::vector<int> q_off(static_cast<size_t>(n_bins) + 1ULL, 0);
    for (int32_t bid : q_bin_id) q_off[static_cast<size_t>(bid) + 1ULL]++;
    for (int b = 1; b <= n_bins; ++b) q_off[static_cast<size_t>(b)] += q_off[static_cast<size_t>(b - 1)];
    std::vector<int> q_cur = q_off;
    std::vector<size_t> q_csr(q_valid_idx.size());
    std::vector<double> bin_cent(static_cast<size_t>(n_bins) * static_cast<size_t>(D), 0.0);

    for (size_t qi = 0; qi < q_valid_idx.size(); ++qi) {
      size_t idx = q_valid_idx[qi];
      int32_t bid = q_bin_id[qi];
      q_csr[static_cast<size_t>(q_cur[static_cast<size_t>(bid)]++)] = idx;
      for (int d = 0; d < D; ++d) {
        bin_cent[static_cast<size_t>(bid) * static_cast<size_t>(D) + static_cast<size_t>(d)] +=
          qm[static_cast<size_t>(d) * N + idx];
      }
    }
    for (int b = 0; b < n_bins; ++b) {
      int cnt = q_off[static_cast<size_t>(b) + 1ULL] - q_off[static_cast<size_t>(b)];
      if (cnt > 0) {
        double invc = 1.0 / static_cast<double>(cnt);
        for (int d = 0; d < D; ++d) {
          bin_cent[static_cast<size_t>(b) * static_cast<size_t>(D) + static_cast<size_t>(d)] *= invc;
        }
      }
    }

    fcv2::FlatClimHash seed_index;
    seed_index.init(std::min<size_t>(n_tv, 16384ULL));
    const auto seed_key = [&](const double* climate) {
      fcv2::ClimBucketKey key{};
      key.nd = nd;
      for (int axis = 0; axis < nd; ++axis) {
        const int dimension = key_dims[axis];
        const double width = (metric_code == 0) ? tv[dimension] : l2_tol;
        key.k[axis] = static_cast<int64_t>(std::floor(climate[dimension] / width));
      }
      return key;
    };
    std::vector<int32_t> seed_id(n_tv);
    int32_t n_seed_buckets = 0;
    for (size_t p = 0; p < n_tv; ++p) {
      const auto key = seed_key(t_rm.data() + p * D);
      seed_id[p] = seed_index.find_or_insert(key, n_seed_buckets);
      if (seed_id[p] == n_seed_buckets) ++n_seed_buckets;
    }
    std::vector<size_t> seed_off(static_cast<size_t>(n_seed_buckets) + 1);
    for (int32_t id : seed_id) ++seed_off[id + 1];
    for (int32_t id = 1; id <= n_seed_buckets; ++id) seed_off[id] += seed_off[id - 1];
    std::vector<size_t> seed_next = seed_off;
    std::vector<size_t> seed_rows(n_tv);
    for (size_t p = 0; p < n_tv; ++p) seed_rows[seed_next[seed_id[p]]++] = p;
    int seed_neighbours = 1;
    for (int axis = 0; axis < nd; ++axis) seed_neighbours *= 3;

    fc::OmpExceptionGuard guard;
#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1 && n_bins >= 4)
#endif
    {
      struct Scratch {
        Scratch(size_t cells, bool bounded_path, bool mce, int dimensions, double inf)
          : frontier(cells, bounded_path), cell_clim_d(mce ? cells : 0ULL),
            c_self(static_cast<size_t>(dimensions)), d_cost(cells, inf), d_km(cells, inf) {}

        fcv2::PathFrontier frontier;
        std::vector<double> cell_clim_d, c_self, d_cost, d_km;
      };
      std::optional<Scratch> scratch;
      try {
        scratch.emplace(N, bounded, mode_mce, D, INF);
      } catch (...) {
        guard.capture();
      }

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
      for (int b = 0; b < n_bins; ++b) {
        if (!scratch || guard.has_error()) continue;
        try {
          auto& [frontier, cell_clim_d, c_self, d_cost, d_km] = *scratch;
          const double* cb = bin_cent.data() + static_cast<size_t>(b) * static_cast<size_t>(D);
          int q0 = q_off[static_cast<size_t>(b)];
          int q1 = q_off[static_cast<size_t>(b) + 1ULL];

          std::fill(d_cost.begin(), d_cost.end(), INF);
          std::fill(d_km.begin(), d_km.end(), INF);
          frontier.reset();

          size_t n_seeds = 0;
          const auto center = seed_key(cb);
          for (int offset = 0; offset < seed_neighbours; ++offset) {
            auto neighbour = center;
            int increments = offset;
            for (int axis = 0; axis < nd; ++axis) {
              neighbour.k[axis] += increments % 3 - 1;
              increments /= 3;
            }
            const int32_t id = seed_index.find(neighbour);
            if (id < 0) continue;
            for (size_t position = seed_off[id]; position < seed_off[id + 1]; ++position) {
              const size_t p = seed_rows[position];
              const double* tfv = t_rm.data() + p * static_cast<size_t>(D);
              if (fcv2::clim_match_row(tfv, cb, tv, D, metric_code, l2_tol2)) {
                frontier.offer(t_valid_idx[p], 0.0, 0.0);
                ++n_seeds;
              }
            }
          }

          if (n_seeds > 0) {
            if (mode_mce) {
              for (size_t i = 0; i < N; ++i) {
                cell_clim_d[i] = passable[i]
                  ? fcv2::clim_dist_colmajor(xm, N, i, cb, tv, D, metric_code)
                  : INF;
              }
            }

            size_t u;
            double cu, length;
            while (frontier.pop(u, cu, length)) {
              const auto u64 = static_cast<int64_t>(u);
              if (!std::isfinite(d_cost[u])) {
                d_cost[u] = cu;
                d_km[u] = length;
              }
              if (cu > max_cost) break;

              int64_t r = u64 / W64;
              int64_t c = u64 - r * W64;
              double ru = rg[u];
              double du_clim = mode_mce ? cell_clim_d[u] : 0.0;

              for (int k = 0; k < 8; ++k) {
                int64_t nr = r + dr[k];
                int64_t nc = c + dc[k];
                if (nr < 0 || nr >= H || nc < 0 || nc >= W) continue;
                int64_t v64 = nr * W64 + nc;
                size_t v = static_cast<size_t>(v64);
                if (!passable[v]) continue;

                const double step_km = step_distance(r, nr, dc[k]);
                const double n_km = length + step_km;
                if (n_km > max_dist_km) continue;

                double r_avg = 0.5 * (ru + rg[v]);
                double step_c;
                if (!mode_mce) {
                  step_c = r_avg * step_km;
                } else {
                  double dv_clim = cell_clim_d[v];
                  double mult_w = 1.0;
                  if (use_warm) {
                    // Reverse search from target -> query:
                    // Forward physical movement is v -> u (check T_u - T_v > 0);
                    // Backward physical movement is u -> v (check T_v - T_u > 0).
                    double dT = is_backward ? (th[v] - th[u]) : (th[u] - th[v]);
                    if (dT > 0.0) mult_w += warm_penalty * (dT * inv_sdt);
                  }
                  step_c = (0.5 * (du_clim + dv_clim) + base_step_cost) * r_avg * mult_w * step_km;
                }
                double n_cost = cu + step_c;
                if (n_cost > max_cost) continue;

                frontier.offer(v, n_cost, n_km);
              }
            }
          }

          // Write strictly to cells owned by bin b (disjoint across bins -> 100% race-free!)
          for (int p = q0; p < q1; ++p) {
            size_t idx = q_csr[static_cast<size_t>(p)];
            // Exact local self-match guard (never falsely marks a locally persistent cell as shifted)
            if (t_ok[idx]) {
              for (int d = 0; d < D; ++d) c_self[static_cast<size_t>(d)] = qm[static_cast<size_t>(d) * N + idx];
              if (fcv2::clim_match_colmajor(tm, N, idx, c_self.data(), tv, D, metric_code, l2_tol2)) {
                p_cost[idx] = 0.0;
                p_dist[idx] = 0.0;
                p_vel[idx]  = 0.0;
                p_mexp[idx] = 0.0;
                p_na[idx]   = FALSE;
                p_approximate[idx] = FALSE;
                continue;
              }
            }
            if (std::isfinite(d_cost[idx]) && d_km[idx] == 0.0) {
              // A bin-centroid seed failed the true cell-level self-match.
              needs_exact[idx] = 1;
              continue;
            }
            if (std::isfinite(d_cost[idx])) {
              p_approximate[idx] = TRUE;
              p_cost[idx] = d_cost[idx];
              p_dist[idx] = d_km[idx];
              p_vel[idx]  = d_km[idx] / dt_yr;
              p_mexp[idx] = (d_km[idx] > 1e-12) ? (d_cost[idx] / d_km[idx]) : 0.0;
              p_na[idx]   = FALSE;
            } else {
              p_na[idx] = TRUE;
            }
          }
        } catch (...) {
          guard.capture();
        }
      }
    }
    guard.rethrow_if_error();
    if (std::find(needs_exact.begin(), needs_exact.end(), 1) != needs_exact.end()) {
      fcv2::PathFrontier frontier(N, bounded);
      std::vector<double> c0(static_cast<size_t>(D));
      size_t checked = 0;
      for (size_t idx : q_valid_idx) {
        if (!needs_exact[idx]) continue;
        if ((checked++ % 128) == 0) Rcpp::checkUserInterrupt();
        exact_query(idx, frontier, c0);
      }
    }
  }

  return List::create(
    _["mce"]           = out_cost,
    _["path_dist_km"]  = out_dist,
    _["path_vel_km_yr"] = out_vel,
    _["mean_exposure"] = out_mean_exp,
    _["no_analogue"]   = out_no_an,
    _["approximate_match"] = out_approximate
  );
}
