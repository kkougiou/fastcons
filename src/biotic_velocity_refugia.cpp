#include <Rcpp.h>
#include "fc_named_result.h"
#include "fc_path_frontier.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <memory>
#include <limits>
#include <queue>
#include <utility>
#include <vector>
#include "fc_omp_guard.h"

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace fcbv {

static constexpr double EARTH_R_KM = 6371.0088;
static constexpr double PI_VAL     = 3.14159265358979323846;
static constexpr double RAD_FACTOR = PI_VAL / 180.0;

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

// Exact 1D squared Euclidean Distance Transform (Felzenszwalb & Huttenlocher 2012)
// Computes out[p] = min_q ( f[q] + h^2 * (p - q)^2 ), safely ignoring f[q] == +Inf.
static void edt_1d_aniso(const double* f, double* out, int n, double h,
                         std::vector<int>& v, std::vector<double>& z) {
  const double INF = std::numeric_limits<double>::infinity();
  const double h2 = h * h;
  int k = -1;
  for (int q = 0; q < n; ++q) {
    if (!std::isfinite(f[q])) continue;
    if (k < 0) {
      k = 0;
      v[0] = q;
      z[0] = -INF;
      z[1] = INF;
      continue;
    }
    double s;
    for (;;) {
      int vk = v[static_cast<size_t>(k)];
      double fq = f[q] + h2 * static_cast<double>(q) * static_cast<double>(q);
      double fv = f[vk] + h2 * static_cast<double>(vk) * static_cast<double>(vk);
      s = (fq - fv) / (2.0 * h2 * static_cast<double>(q - vk));
      if (s > z[static_cast<size_t>(k)]) break;
      --k;
      if (k < 0) {
        k = 0;
        v[0] = q;
        z[0] = -INF;
        z[1] = INF;
        goto next_q;
      }
    }
    ++k;
    v[static_cast<size_t>(k)] = q;
    z[static_cast<size_t>(k)] = s;
    z[static_cast<size_t>(k + 1)] = INF;
    next_q:;
  }

  if (k < 0) {
    for (int p = 0; p < n; ++p) out[p] = INF;
    return;
  }

  int cur = 0;
  for (int p = 0; p < n; ++p) {
    double pd = static_cast<double>(p);
    while (z[static_cast<size_t>(cur + 1)] < pd) ++cur;
    int vk = v[static_cast<size_t>(cur)];
    double dq = pd - static_cast<double>(vk);
    out[p] = h2 * dq * dq + f[vk];
  }
}

// Exact 2D anisotropic squared EDT on H x W regular projected grid -> distance in km
static void edt_2d_km(const std::vector<uint8_t>& is_target, int H, int W,
                      double dx_km, double dy_km, std::vector<double>& dist_km,
                      std::vector<double>& tmp_grid,
                      std::vector<double>& col_in, std::vector<double>& col_out,
                      std::vector<double>& row_out,
                      std::vector<int>& v_buf, std::vector<double>& z_buf) {
  const double INF = std::numeric_limits<double>::infinity();
  const size_t N = static_cast<size_t>(H) * static_cast<size_t>(W);
  tmp_grid.assign(N, INF);
  dist_km.assign(N, INF);

  // Pass 1: transform each column along Y (dy_km)
  for (int c = 0; c < W; ++c) {
    for (int r = 0; r < H; ++r) {
      size_t idx = static_cast<size_t>(r) * static_cast<size_t>(W) + static_cast<size_t>(c);
      col_in[static_cast<size_t>(r)] = is_target[idx] ? 0.0 : INF;
    }
    edt_1d_aniso(col_in.data(), col_out.data(), H, dy_km, v_buf, z_buf);
    for (int r = 0; r < H; ++r) {
      tmp_grid[static_cast<size_t>(r) * static_cast<size_t>(W) + static_cast<size_t>(c)] = col_out[static_cast<size_t>(r)];
    }
  }

  // Pass 2: transform each row along X (dx_km)
  for (int r = 0; r < H; ++r) {
    const double* row_in = tmp_grid.data() + static_cast<size_t>(r) * static_cast<size_t>(W);
    edt_1d_aniso(row_in, row_out.data(), W, dx_km, v_buf, z_buf);
    for (int c = 0; c < W; ++c) {
      double d2 = row_out[static_cast<size_t>(c)];
      dist_km[static_cast<size_t>(r) * static_cast<size_t>(W) + static_cast<size_t>(c)] =
        std::isfinite(d2) ? std::sqrt(std::max(0.0, d2)) : INF;
    }
  }
}

// Minimise resistance-weighted cost among paths within the physical distance limit.
static void multi_source_barrier(const double* res, int H, int W,
                                 const double* dx_row_m, double dy_m,
                                 const std::vector<size_t>& sources, double max_dist_km,
                                 std::vector<double>& dist_km, std::vector<double>& cost) {
  const size_t N = static_cast<size_t>(H) * static_cast<size_t>(W);
  const double INF = std::numeric_limits<double>::infinity();
  dist_km.assign(N, INF);
  cost.assign(N, INF);
  if (sources.empty()) return;

  const double dy_km = dy_m / 1000.0;
  const double max_dx_km = *std::max_element(dx_row_m, dx_row_m + H) / 1000.0;
  const double max_step_km = std::hypot(max_dx_km, dy_km);
  fcv2::PathFrontier path(N, max_dist_km < static_cast<double>(N - 1) * max_step_km);
  path.reset();

  for (size_t s : sources) {
    if (s >= N) continue;
    double rs = res[s];
    if (!std::isfinite(rs) || rs <= 0.0) continue;
    path.offer(s, 0.0, 0.0);
  }

  static constexpr int dr[8] = {-1, -1, -1,  0, 0,  1, 1, 1};
  static constexpr int dc[8] = {-1,  0,  1, -1, 1, -1, 0, 1};
  const int64_t W64 = static_cast<int64_t>(W);
  size_t u;
  double route_cost, route_km;
  while (path.pop(u, route_cost, route_km)) {
    if (route_cost < cost[u] || (route_cost == cost[u] && route_km < dist_km[u])) {
      cost[u] = route_cost;
      dist_km[u] = route_km;
    }
    const auto u64 = static_cast<int64_t>(u);

    int64_t r = u64 / W64;
    int64_t c = u64 - r * W64;
    double ru = res[u];

    for (int k = 0; k < 8; ++k) {
      int64_t nr = r + dr[k];
      int64_t nc = c + dc[k];
      if (nr < 0 || nr >= H || nc < 0 || nc >= W) continue;
      int64_t v64 = nr * W64 + nc;
      size_t v = static_cast<size_t>(v64);
      double rv = res[v];
      if (!std::isfinite(rv) || rv <= 0.0) continue;

      double dx_km = 0.5 * (dx_row_m[r] + dx_row_m[nr]) / 1000.0;
      double step_km = (dr[k] == 0) ? dx_km :
                       (dc[k] == 0) ? dy_km :
                                      std::hypot(dx_km, dy_km);
      const double next_km = route_km + step_km;
      const double next_cost = route_cost + (0.5 * ru + 0.5 * rv) * step_km;
      if (next_km <= max_dist_km && std::isfinite(next_cost)) path.offer(v, next_cost, next_km);
    }
  }
}

// Chord distance is monotone in great-circle distance. A sphere in
// three coordinates also gives valid pruning across the antimeridian.
class VelocityKDTree {
 public:
  VelocityKDTree(const std::vector<size_t>& target, const double* x, const double* y, bool lonlat)
    : x_(x), y_(y), lonlat_(lonlat), dimensions_(lonlat ? 3 : 2) {
    points_.reserve(target.size());
    for (size_t cell : target) points_.push_back({coordinate(cell), cell});
    arrange(0, points_.size(), 0);
  }

  double nearest_km(size_t query, double limit) const {
    const auto position = coordinate(query);
    double best = std::numeric_limits<double>::infinity();
    const double arc = std::min(limit / EARTH_R_KM, PI_VAL);
    const double radius = lonlat_ ? 2 * std::sin(0.5 * arc) : limit;
    visit(0, points_.size(), 0, query, position, radius * radius, limit, best);
    return best;
  }

 private:
  using Position = std::array<double, 3>;
  struct Point { Position location; size_t cell; };
  const double* x_;
  const double* y_;
  bool lonlat_;
  int dimensions_;
  std::vector<Point> points_;

  Position coordinate(size_t cell) const noexcept {
    if (!lonlat_) return {x_[cell] / 1000.0, y_[cell] / 1000.0, 0.0};
    const double lon = x_[cell] * RAD_FACTOR, lat = y_[cell] * RAD_FACTOR;
    const double parallel = std::cos(lat);
    return {parallel * std::cos(lon), parallel * std::sin(lon), std::sin(lat)};
  }

  void arrange(size_t first, size_t last, int axis) {
    if (last - first <= 1) return;
    const size_t middle = first + (last - first) / 2;
    std::nth_element(points_.begin() + first, points_.begin() + middle, points_.begin() + last,
      [axis](const Point& a, const Point& b) {
        if (a.location[axis] != b.location[axis]) return a.location[axis] < b.location[axis];
        return a.cell < b.cell;
      });
    const int next = (axis + 1) % dimensions_;
    arrange(first, middle, next);
    arrange(middle + 1, last, next);
  }

  void visit(size_t first, size_t last, int axis, size_t query, const Position& position,
             double max_square, double limit, double& best) const {
    if (first == last || best == 0.0) return;
    const size_t middle = first + (last - first) / 2;
    const Point& point = points_[middle];
    const double delta = position[axis] - point.location[axis];
    const double km = query == point.cell ? 0.0 : (lonlat_ ?
      haversine_km(x_[query], y_[query], x_[point.cell], y_[point.cell]) :
      std::hypot(x_[query] - x_[point.cell], y_[query] - y_[point.cell]) / 1000.0);
    if (km <= limit) best = std::min(best, km);
    const int next = (axis + 1) % dimensions_;
    if (delta <= 0.0) visit(first, middle, next, query, position, max_square, limit, best);
    else visit(middle + 1, last, next, query, position, max_square, limit, best);
    double bound = max_square;
    if (std::isfinite(best)) {
      const double radius = lonlat_ ? 2 * std::sin(0.5 * best / EARTH_R_KM) : best;
      bound = radius * radius;
    }
    const double margin = 64.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, bound);
    if (delta * delta > bound + margin) return;
    if (delta <= 0.0) visit(middle + 1, last, next, query, position, max_square, limit, best);
    else visit(first, middle, next, query, position, max_square, limit, best);
  }
};

static inline double exact_median_inplace(std::vector<double>& v) {
  if (v.empty()) return NA_REAL;
  size_t n = v.size();
  size_t mid = n / 2ULL;
  std::nth_element(v.begin(), v.begin() + static_cast<ptrdiff_t>(mid), v.end());
  double hi = v[mid];
  if (n % 2ULL == 1ULL) return hi;
  double lo = *std::max_element(v.begin(), v.begin() + static_cast<ptrdiff_t>(mid));
  return 0.5 * (lo + hi);
}

// Dense input remains available for callers that request species matrices.
// Streamed raster input is packed by species. Cube slices keep the shared
// cell-major byte layout and scatter through their actual raster cell IDs.
class OccupancyView {
 public:
  size_t n_cells;
  int n_species;

  OccupancyView(SEXP input, size_t cells) : n_cells(cells), n_species(0) {
    if (Rf_isMatrix(input) && TYPEOF(input) == INTSXP) {
      Rcpp::IntegerMatrix values(input);
      if (static_cast<size_t>(values.nrow()) != cells) Rcpp::stop("Occupancy raster cell count differs.");
      dense_ = INTEGER(values);
      n_species = values.ncol();
      return;
    }
    Rcpp::List packed(input);
    n_species = Rcpp::as<int>(packed["n_species"]);
    const std::string layout = Rcpp::as<std::string>(packed["layout"]);
    if (n_species < 1) Rcpp::stop("At least one occupancy species is required.");
    if (layout == "species_columns") {
      const Rcpp::List columns = packed["columns"];
      if (columns.size() != n_species) Rcpp::stop("Invalid occupancy column count.");
      stride_ = (cells + 7) / 8;
      columns_.resize(n_species);
      for (int species = 0; species < n_species; ++species) {
        const SEXP column = columns[species];
        auto& cooked = columns_[species];
        if (TYPEOF(column) == RAWSXP) {
          if (static_cast<size_t>(XLENGTH(column)) != stride_) Rcpp::stop("Invalid packed column width.");
          cooked.bytes = RAW(column);
        } else if (TYPEOF(column) == INTSXP) {
          cooked.cells = INTEGER(column);
          cooked.length = static_cast<size_t>(XLENGTH(column));
          int previous = 0;
          for (size_t i = 0; i < cooked.length; ++i) {
            const int cell = cooked.cells[i];
            if (cell <= previous || static_cast<size_t>(cell) > cells) {
              Rcpp::stop("Sparse occupancy columns require sorted distinct raster cell IDs.");
            }
            previous = cell;
          }
        } else {
          Rcpp::stop("Occupancy columns must contain raw or sparse integer data.");
        }
      }
      return;
    }
    Rcpp::RawVector bits = packed["bits_raw"];
    bytes_ = RAW(bits);
    if (layout == "species_major_u8") {
      stride_ = (cells + 7) / 8;
      if (static_cast<size_t>(bits.size()) != stride_ * n_species) Rcpp::stop("Invalid occupancy payload size.");
      return;
    }
    if (layout != "cell_major_u64_le") Rcpp::stop("Unknown packed occupancy layout.");
    if (packed.containsElementNamed("species_order")) {
      const Rcpp::IntegerVector order = packed["species_order"];
      if (order.size() != n_species) Rcpp::stop("Invalid packed species order.");
      std::vector<bool> seen(n_species, false);
      for (int species : order) {
        if (species < 1 || species > n_species || seen[species - 1]) {
          Rcpp::stop("Packed species order must be a permutation.");
        }
        seen[species - 1] = true;
        species_order_.push_back(species - 1);
      }
    }
    stride_ = 8 * ((static_cast<size_t>(n_species) + 63) / 64);
    const Rcpp::IntegerVector indices = packed["cells"];
    if (static_cast<size_t>(bits.size()) != stride_ * indices.size()) Rcpp::stop("Invalid cube occupancy payload size.");
    row_.assign(cells, -1);
    for (R_xlen_t i = 0; i < indices.size(); ++i) {
      const int cell = indices[i];
      if (cell < 1 || static_cast<size_t>(cell) > cells || row_[cell - 1] >= 0) {
        Rcpp::stop("Invalid or duplicate raster cell in occupancy payload.");
      }
      row_[cell - 1] = static_cast<int>(i);
    }
  }

  bool present(size_t cell, int species) const noexcept {
    if (dense_) return dense_[static_cast<size_t>(species) * n_cells + cell] > 0;
    if (!columns_.empty()) {
      const auto& column = columns_[species];
      if (column.bytes) return column.bytes[cell / 8] & (1U << (cell % 8));
      return column.length > 0 && std::binary_search(column.cells, column.cells + column.length,
                                                     static_cast<int>(cell + 1));
    }
    if (row_.empty()) return bytes_[static_cast<size_t>(species) * stride_ + cell / 8] & (1U << (cell % 8));
    if (row_[cell] < 0) return false;
    if (!species_order_.empty()) species = species_order_[species];
    return bytes_[static_cast<size_t>(row_[cell]) * stride_ + species / 8] & (1U << (species % 8));
  }

  void collect(int species, std::vector<size_t>& occupied) const {
    occupied.clear();
    if (!columns_.empty() && !columns_[species].bytes) {
      const auto& column = columns_[species];
      for (size_t i = 0; i < column.length; ++i) occupied.push_back(column.cells[i] - 1);
      return;
    }
    for (size_t cell = 0; cell < n_cells; ++cell) {
      if (present(cell, species)) occupied.push_back(cell);
    }
  }

 private:
  struct Column {
    const Rbyte* bytes = nullptr;
    const int* cells = nullptr;
    size_t length = 0;
  };
  const int* dense_ = nullptr;
  const Rbyte* bytes_ = nullptr;
  size_t stride_ = 0;
  std::vector<int> row_;
  std::vector<int> species_order_;
  std::vector<Column> columns_;
};

struct GridCrop {
  int row = 0, col = 0, height = 0, width = 0;
  size_t index(size_t cell, int grid_width) const noexcept {
    return (cell / grid_width - row) * width + (cell % grid_width - col);
  }
};

static GridCrop union_crop(const std::vector<size_t>& current, const std::vector<size_t>& future,
                           int rows, int columns) {
  int top = rows, left = columns, bottom = -1, right = -1;
  for (const auto* support : {&current, &future}) {
    for (size_t cell : *support) {
      const int r = static_cast<int>(cell / columns), c = static_cast<int>(cell % columns);
      top = std::min(top, r);
      left = std::min(left, c);
      bottom = std::max(bottom, r);
      right = std::max(right, c);
    }
  }
  return {top, left, bottom - top + 1, right - left + 1};
}

struct SpeciesVelocity {
  std::vector<size_t> current, future;
  std::vector<double> forward, backward;
  double forward_cost = NA_REAL, backward_cost = NA_REAL;
  std::vector<uint8_t> target_mask;
  std::vector<double> distance, resistance_cost, intermediate, col_in, col_out, row_out, boundary;
  std::vector<int> envelope;

  void calculate(const std::vector<size_t>& query, const std::vector<size_t>& target,
                 const OccupancyView& target_view, int species, int H, int W,
                 const double* dx, double dy, const double* x, const double* y,
                 bool lonlat, bool use_kd, const double* resistance, double limit, double elapsed,
                 GridCrop crop, std::vector<double>& result, double& mean_cost) {
    const double inf = std::numeric_limits<double>::infinity();
    result.assign(query.size(), inf);
    mean_cost = NA_REAL;
    if (query.empty() || target.empty()) return;
    if (resistance) {
      multi_source_barrier(resistance, H, W, dx, dy, target, limit, distance, resistance_cost);
      double sum_cost = 0.0;
      size_t reachable = 0;
      for (size_t i = 0; i < query.size(); ++i) {
        const size_t cell = query[i];
        const bool persistent = target_view.present(cell, species);
        result[i] = persistent ? 0.0 : distance[cell] / elapsed;
        if (std::isfinite(result[i])) {
          if (!persistent) sum_cost += resistance_cost[cell];
          ++reachable;
        }
      }
      if (reachable > 0) mean_cost = sum_cost / reachable;
      return;
    }
    if (lonlat || use_kd) {
      const VelocityKDTree tree(target, x, y, lonlat);
      for (size_t i = 0; i < query.size(); ++i) result[i] = tree.nearest_km(query[i], limit) / elapsed;
      return;
    }
    target_mask.assign(static_cast<size_t>(crop.height) * crop.width, 0);
    for (size_t cell : target) target_mask[crop.index(cell, W)] = 1;
    col_in.resize(crop.height);
    col_out.resize(crop.height);
    row_out.resize(crop.width);
    envelope.resize(std::max(crop.height, crop.width));
    boundary.resize(envelope.size() + 1);
    edt_2d_km(target_mask, crop.height, crop.width, dx[0] / 1000.0, dy / 1000.0,
              distance, intermediate, col_in, col_out, row_out, envelope, boundary);
    for (size_t i = 0; i < query.size(); ++i) {
      const double km = distance[crop.index(query[i], W)];
      if (km <= limit) result[i] = km / elapsed;
    }
  }
};

struct VelocityWindow {
  size_t first_cell = 0;
  size_t end_cell = 0;
  size_t forward_count = 0;
  size_t backward_count = 0;
  size_t forward_start = 0;
  size_t backward_start = 0;
  size_t forward_written = 0;
  size_t backward_written = 0;
};

struct VelocityRecord {
  double value;
  uint32_t cell;
  uint32_t reserved;
};

// The spool is private to this call. One seekable file avoids opening a
// descriptor for every window. Both directions keep their species order.
class VelocitySpool {
 public:
  explicit VelocitySpool(const std::filesystem::path& path) : path_(path) {
    stream_.open(path_, std::ios::in | std::ios::out | std::ios::binary | std::ios::trunc);
    if (!stream_) throw std::runtime_error("Could not open the biotic velocity spool.");
  }

  ~VelocitySpool() {
    stream_.close();
    std::error_code error;
    std::filesystem::remove(path_, error);
  }

  void write(size_t offset, const std::vector<VelocityRecord>& records) {
    stream_.seekp(static_cast<std::streamoff>(offset * sizeof(VelocityRecord)));
    stream_.write(reinterpret_cast<const char*>(records.data()),
                  static_cast<std::streamsize>(records.size() * sizeof(VelocityRecord)));
    if (!stream_) throw std::runtime_error("Could not write the biotic velocity spool.");
  }

  void finish_writing() {
    stream_.flush();
    if (!stream_) throw std::runtime_error("Could not flush the biotic velocity spool.");
  }

  void read(size_t offset, std::vector<VelocityRecord>& records) {
    stream_.seekg(static_cast<std::streamoff>(offset * sizeof(VelocityRecord)));
    stream_.read(reinterpret_cast<char*>(records.data()),
                 static_cast<std::streamsize>(records.size() * sizeof(VelocityRecord)));
    if (!stream_) throw std::runtime_error("Could not read the biotic velocity spool.");
  }

 private:
  std::filesystem::path path_;
  std::fstream stream_;
};

} // namespace fcbv

// 1. C++17 OpenMP Pixel-Level Forward & Backward Biotic Velocity (Carroll 2015 / Liu 2025)
// Supports exact geodesic (cropped anisotropic 2D EDT for projected; spherical k-d tree for lon/lat)
// AND barrier-aware multi-source 8-neighbour Dijkstra (respecting sea/resistance NA barriers).
// [[Rcpp::export(rng = false)]]
List biotic_velocity_pixel_cpp(SEXP cur_bin,
                               SEXP fut_bin,
                               int H, int W,
                               NumericVector dx_row_m,
                               double dy_m,
                               NumericVector x_coord,
                               NumericVector y_coord,
                               bool is_lonlat = false,
                               int dist_mode = 0,
                               NumericVector res_grid = NumericVector::create(),
                               double dt_yr = 50.0,
                               double max_dist_km = 1e9,
                               bool keep_species_matrices = false,
                               int n_threads = 1,
                               LogicalVector assessable = LogicalVector::create(),
                               int destination_budget_bytes = 83886080) {

  if (H <= 0 || W <= 0) stop("`H` and `W` must be positive.");
  const size_t N = static_cast<size_t>(H) * W;
  if (N > static_cast<size_t>(std::numeric_limits<int>::max()) ||
      dx_row_m.size() != H || static_cast<size_t>(x_coord.size()) != N ||
      static_cast<size_t>(y_coord.size()) != N) stop("Invalid biotic velocity grid dimensions.");
  const fcbv::OccupancyView current(cur_bin, N), future(fut_bin, N);
  const int S = current.n_species;
  if (S < 1 || future.n_species != S) stop("Occupancy stacks must have matching species counts.");
  if (assessable.size() != 0 && assessable.size() != S) stop("Assessment coverage must match species counts.");
  const int* coverage = assessable.size() ? LOGICAL(assessable) : nullptr;
  if (dist_mode == 1 && static_cast<size_t>(res_grid.size()) != N) {
    stop("Barrier resistance must contain H * W cells.");
  }
  const double* dx = REAL(dx_row_m);
  const double* x = REAL(x_coord);
  const double* y = REAL(y_coord);
  const double* resistance = dist_mode == 1 ? REAL(res_grid) : nullptr;
  IntegerVector sp_ncur(S), sp_nfut(S), sp_npers(S);
  NumericVector sp_fwd_med(S, NA_REAL), sp_fwd_mean(S, NA_REAL), sp_fwd_fin(S, NA_REAL);
  NumericVector sp_bwd_med(S, NA_REAL), sp_bwd_mean(S, NA_REAL), sp_bwd_fin(S, NA_REAL);
  NumericVector sp_fwd_cost(S, NA_REAL), sp_bwd_cost(S, NA_REAL);
  LogicalVector sp_extinct(S);
  NumericVector c_fwd_med(N, NA_REAL), c_fwd_mean(N, NA_REAL), c_fwd_unr(N, NA_REAL);
  NumericVector c_bwd_med(N, NA_REAL), c_bwd_mean(N, NA_REAL), c_bwd_unr(N, NA_REAL);
  IntegerVector c_sr_cur(N), c_sr_fut(N);
  // Pass 1 counts exactly the occupied slots and establishes cell-major offsets.
  std::vector<size_t> occupied_cur, occupied_fut;
  for (int species = 0; species < S; ++species) {
    current.collect(species, occupied_cur);
    future.collect(species, occupied_fut);
    sp_ncur[species] = static_cast<int>(occupied_cur.size());
    sp_nfut[species] = static_cast<int>(occupied_fut.size());
    for (size_t cell : occupied_cur) ++c_sr_cur[cell];
    for (size_t cell : occupied_fut) ++c_sr_fut[cell];
    size_t first = 0, second = 0;
    while (first < occupied_cur.size() && second < occupied_fut.size()) {
      const size_t a = occupied_cur[first], b = occupied_fut[second];
      if (a == b) ++sp_npers[species];
      first += (a <= b);
      second += (b <= a);
    }
    sp_extinct[species] = coverage && coverage[species] != TRUE ? NA_LOGICAL :
      static_cast<int>(sp_ncur[species] > 0 && sp_nfut[species] == 0);
  }
  NumericMatrix fwd_mat, bwd_mat;
  if (keep_species_matrices) {
    fwd_mat = NumericMatrix(static_cast<int>(N), S);
    bwd_mat = NumericMatrix(static_cast<int>(N), S);
    std::fill(fwd_mat.begin(), fwd_mat.end(), NA_REAL);
    std::fill(bwd_mat.begin(), bwd_mat.end(), NA_REAL);
  }

  constexpr size_t maximum_bytes = 80ULL * 1024 * 1024;
  if (destination_budget_bytes < static_cast<int>(sizeof(double)) ||
      static_cast<size_t>(destination_budget_bytes) > maximum_bytes) {
    stop("The biotic velocity destination budget must be positive and at most 80 MiB.");
  }
  const size_t value_budget = static_cast<size_t>(destination_budget_bytes) / sizeof(double);
  std::vector<fcbv::VelocityWindow> windows;
  size_t next_record = 0;
  size_t destination_peak = 0;
  const size_t max_records = static_cast<size_t>(std::numeric_limits<std::streamoff>::max()) /
    sizeof(fcbv::VelocityRecord);
  for (size_t start_cell = 0; start_cell < N;) {
    fcbv::VelocityWindow window;
    window.first_cell = window.end_cell = start_cell;
    size_t slots = 0;
    while (window.end_cell < N) {
      const size_t cell = window.end_cell;
      const size_t count = static_cast<size_t>(c_sr_cur[cell]) + static_cast<size_t>(c_sr_fut[cell]);
      if (count > value_budget) stop("One cell exceeds the biotic velocity destination budget.");
      if (count > value_budget - slots) break;
      slots += count;
      window.forward_count += static_cast<size_t>(c_sr_cur[cell]);
      window.backward_count += static_cast<size_t>(c_sr_fut[cell]);
      ++window.end_cell;
    }
    if (slots > max_records - next_record) stop("Biotic velocity spool offsets exceed the supported file size.");
    window.forward_start = next_record;
    window.backward_start = next_record + window.forward_count;
    next_record += slots;
    destination_peak = std::max(destination_peak, slots * sizeof(double));
    start_cell = window.end_cell;
    windows.push_back(window);
  }

  const auto make_offsets = [](const IntegerVector& counts, size_t first, size_t end) {
    std::vector<size_t> offsets(end - first + 1U, 0);
    for (size_t cell = first; cell < end; ++cell) {
      offsets[cell - first + 1U] = offsets[cell - first] + static_cast<size_t>(counts[cell]);
    }
    return offsets;
  };
  constexpr size_t spool_batch = 32768U;
  std::unique_ptr<fcbv::VelocitySpool> spool;
  std::vector<fcbv::VelocityRecord> records;
  std::vector<double> single_forward, single_backward;
  std::vector<size_t> single_f_offset, single_b_offset, single_f_next, single_b_next;
  if (windows.size() > 1U) {
    const Function make_temp = Environment::base_env()["tempfile"];
    const CharacterVector file = make_temp(Named("pattern") = "biotic-velocity-");
    const String name = file[0];
    spool = std::make_unique<fcbv::VelocitySpool>(std::filesystem::u8path(Rf_translateCharUTF8(name.get_sexp())));
    records.reserve(spool_batch);
  } else {
    single_f_offset = make_offsets(c_sr_cur, 0, N);
    single_b_offset = make_offsets(c_sr_fut, 0, N);
    single_f_next = single_f_offset;
    single_b_next = single_b_offset;
    single_forward.resize(single_f_offset.back());
    single_backward.resize(single_b_offset.back());
  }

  const auto route = [&](const std::vector<size_t>& indices, const std::vector<double>& values,
                         bool forward) {
    if (!spool) {
      auto& cursor = forward ? single_f_next : single_b_next;
      auto& destination = forward ? single_forward : single_backward;
      for (size_t i = 0; i < indices.size(); ++i) destination[cursor[indices[i]]++] = values[i];
      return;
    }
    size_t window_id = 0;
    for (size_t i = 0; i < indices.size();) {
      while (indices[i] >= windows[window_id].end_cell) ++window_id;
      auto& window = windows[window_id];
      records.clear();
      while (i < indices.size() && indices[i] < window.end_cell && records.size() < spool_batch) {
        records.push_back({values[i], static_cast<uint32_t>(indices[i] - window.first_cell), 0});
        ++i;
      }
      size_t& written = forward ? window.forward_written : window.backward_written;
      const size_t start = forward ? window.forward_start : window.backward_start;
      const size_t count = forward ? window.forward_count : window.backward_count;
      if (written > count || records.size() > count - written) {
        throw std::runtime_error("Biotic velocity spool exceeded its declared window occupancy.");
      }
      spool->write(start + written, records);
      written += records.size();
    }
  };

  int workers = 1;
#ifdef _OPENMP
  const size_t bytes_per_worker = (resistance ? 96ULL : 64ULL) * N;
  workers = std::min({n_threads, S, static_cast<int>(std::max(1ULL,
    48ULL * 1024 * 1024 / std::max(1ULL, static_cast<unsigned long long>(bytes_per_worker))))});
#else
  (void)n_threads;
#endif
  std::vector<fcbv::SpeciesVelocity> tile(workers);
  std::vector<double> finite;
  size_t directed_searches = 0;
  // Each species produces both directed fields once. Scatter from worker
  // tiles in species order to keep summation and exact medians reproducible.
  for (int first = 0; first < S; first += workers) {
    if ((first % 32) == 0) Rcpp::checkUserInterrupt();
    const int active = std::min(workers, S - first);
    fc::OmpExceptionGuard guard;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(workers) if(active > 1)
#endif
    for (int offset = 0; offset < active; ++offset) {
      if (guard.has_error()) continue;
      try {
        const int species = first + offset;
        auto& work = tile[offset];
        current.collect(species, work.current);
        future.collect(species, work.future);
        if (coverage && coverage[species] != TRUE) {
          work.forward.assign(work.current.size(), NA_REAL);
          work.backward.assign(work.future.size(), NA_REAL);
          work.forward_cost = work.backward_cost = NA_REAL;
          continue;
        }
        fcbv::GridCrop crop;
        if (!is_lonlat && !resistance && dist_mode != 2 && !work.current.empty() && !work.future.empty()) {
          crop = fcbv::union_crop(work.current, work.future, H, W);
        }
        work.calculate(work.current, work.future, future, species, H, W, dx, dy_m, x, y,
                       is_lonlat, dist_mode == 2, resistance, max_dist_km, dt_yr, crop,
                       work.forward, work.forward_cost);
        work.calculate(work.future, work.current, current, species, H, W, dx, dy_m, x, y,
                       is_lonlat, dist_mode == 2, resistance, max_dist_km, dt_yr, crop,
                       work.backward, work.backward_cost);
      } catch (...) {
        guard.capture();
      }
    }
    guard.rethrow_if_error();
    for (int offset = 0; offset < active; ++offset) {
      const int species = first + offset;
      const auto& work = tile[offset];
      const bool assessed = !coverage || coverage[species] == TRUE;
      if (assessed && !work.current.empty() && !work.future.empty()) directed_searches += 2U;
      const auto summarize_species = [&](const std::vector<size_t>& indices,
                                         const std::vector<double>& values,
                                         double& median, double& mean, double& fraction,
                                         NumericMatrix& matrix) {
        if (indices.empty()) return;
        double sum = 0.0;
        finite.clear();
        for (size_t i = 0; i < indices.size(); ++i) {
          const double value = values[i];
          if (std::isfinite(value)) {
            finite.push_back(value);
            sum += value;
          }
          if (keep_species_matrices) matrix(indices[i], species) = value;
        }
        if (assessed) {
          fraction = 100.0 * static_cast<double>(finite.size()) / indices.size();
          if (!finite.empty()) {
            mean = sum / finite.size();
            median = fcbv::exact_median_inplace(finite);
          }
        }
      };
      summarize_species(work.current, work.forward, sp_fwd_med[species], sp_fwd_mean[species],
                        sp_fwd_fin[species], fwd_mat);
      summarize_species(work.future, work.backward, sp_bwd_med[species], sp_bwd_mean[species],
                        sp_bwd_fin[species], bwd_mat);
      sp_fwd_cost[species] = work.forward_cost;
      sp_bwd_cost[species] = work.backward_cost;
      route(work.current, work.forward, true);
      route(work.future, work.backward, false);
    }
  }
  if (spool) spool->finish_writing();

  const auto read_window = [&](size_t start, size_t count, const std::vector<size_t>& offsets,
                               std::vector<double>& values) {
    values.resize(count);
    auto cursor = offsets;
    for (size_t read = 0; read < count;) {
      records.resize(std::min(spool_batch, count - read));
      spool->read(start + read, records);
      for (const auto& record : records) {
        const size_t cell = record.cell;
        if (cell >= cursor.size() - 1U || cursor[cell] >= offsets[cell + 1U]) {
          throw std::runtime_error("Invalid cell occupancy in the biotic velocity spool.");
        }
        values[cursor[cell]++] = record.value;
      }
      read += records.size();
    }
  };
  for (const auto& window : windows) {
    Rcpp::checkUserInterrupt();
    const size_t start_cell = window.first_cell;
    const size_t width = window.end_cell - start_cell;
    std::vector<size_t> f_off, b_off;
    std::vector<double> f_values, b_values;
    if (spool) {
      if (window.forward_written != window.forward_count || window.backward_written != window.backward_count) {
        throw std::runtime_error("Incomplete biotic velocity spool window.");
      }
      f_off = make_offsets(c_sr_cur, start_cell, window.end_cell);
      b_off = make_offsets(c_sr_fut, start_cell, window.end_cell);
      read_window(window.forward_start, window.forward_count, f_off, f_values);
      read_window(window.backward_start, window.backward_count, b_off, b_values);
    } else {
      f_off = std::move(single_f_offset);
      b_off = std::move(single_b_offset);
      f_values = std::move(single_forward);
      b_values = std::move(single_backward);
    }
    const auto aggregate = [&](const std::vector<size_t>& offsets, const std::vector<double>& values,
                               NumericVector& median, NumericVector& mean, NumericVector& unavailable) {
      for (size_t local = 0; local < width; ++local) {
        const size_t count = offsets[local + 1] - offsets[local];
        if (count == 0) continue;
        finite.clear();
        double sum = 0.0;
        size_t assessed = 0;
        for (size_t p = offsets[local]; p < offsets[local + 1]; ++p) {
          if (std::isnan(values[p])) continue;
          ++assessed;
          if (std::isfinite(values[p])) {
            finite.push_back(values[p]);
            sum += values[p];
          }
        }
        if (assessed == 0) continue;
        const size_t cell = start_cell + local;
        unavailable[cell] = static_cast<double>(assessed - finite.size()) / assessed;
        if (!finite.empty()) {
          mean[cell] = sum / finite.size();
          median[cell] = fcbv::exact_median_inplace(finite);
        }
      }
    };
    aggregate(f_off, f_values, c_fwd_med, c_fwd_mean, c_fwd_unr);
    aggregate(b_off, b_values, c_bwd_med, c_bwd_mean, c_bwd_unr);
  }

  fc::NamedResult out(List::create(
    _["n_cur"]          = sp_ncur,
    _["n_fut"]          = sp_nfut,
    _["n_persist"]      = sp_npers,
    _["fwd_median"]     = sp_fwd_med,
    _["fwd_mean"]       = sp_fwd_mean,
    _["fwd_finite_pct"] = sp_fwd_fin,
    _["bwd_median"]     = sp_bwd_med,
    _["bwd_mean"]       = sp_bwd_mean,
    _["bwd_finite_pct"] = sp_bwd_fin,
    _["extinct_flag"]   = sp_extinct,
    _["cell_fwd_med"]   = c_fwd_med,
    _["cell_fwd_mean"]  = c_fwd_mean,
    _["cell_fwd_unr"]   = c_fwd_unr,
    _["cell_bwd_med"]   = c_bwd_med,
    _["cell_bwd_mean"]  = c_bwd_mean,
    _["cell_bwd_unr"]   = c_bwd_unr,
    _["sr_cur"]         = c_sr_cur,
    _["sr_fut"]         = c_sr_fut
  ), 4 + (resistance ? 2 : 0) + (keep_species_matrices ? 2 : 0));

  out.add("cell_windows", static_cast<int>(windows.size()));
  out.add("directed_searches", static_cast<double>(directed_searches));
  out.add("destination_peak_bytes", static_cast<double>(destination_peak));
  out.add("spool_buffer_bytes", spool ? static_cast<double>(spool_batch * sizeof(fcbv::VelocityRecord)) : 0.0);
  if (resistance) {
    out.add("fwd_mean_resistance_km", sp_fwd_cost);
    out.add("bwd_mean_resistance_km", sp_bwd_cost);
  }
  if (keep_species_matrices) {
    out.add("fwd_mat", fwd_mat);
    out.add("bwd_mat", bwd_mat);
  }
  return out.finish();
}

// 2. C++17 OpenMP Liu et al. (2025) 3-Type Functional Climatic Refugia Aggregation
// Mutually exclusive states per (cell, species):
//   in_situ, stepping_stone, ex_situ, lost_isolated, uncolonizable_gain
// Guarantees exact identities:
//   in_situ + stepping_stone + lost_isolated == weighted SR_cur
//   in_situ + ex_situ + uncolonizable_gain   == weighted SR_fut
// [[Rcpp::export(rng = false)]]
List biotic_refugia_agg_cpp(IntegerMatrix cur_bin,
                            IntegerMatrix fut_bin,
                            NumericMatrix fwd_vel,
                            NumericMatrix bwd_vel,
                            NumericVector disp_lim,
                            NumericVector sp_weights,
                            int n_threads = 1) {
  const size_t N = static_cast<size_t>(cur_bin.nrow());
  const int S = cur_bin.ncol();
  if (static_cast<size_t>(fut_bin.nrow()) != N || fut_bin.ncol() != S ||
      static_cast<size_t>(fwd_vel.nrow()) != N || fwd_vel.ncol() != S ||
      static_cast<size_t>(bwd_vel.nrow()) != N || bwd_vel.ncol() != S ||
      disp_lim.size() != S || sp_weights.size() != S) {
    stop("Dimension mismatch in `biotic_refugia_agg_cpp`.");
  }

  const int* cb = INTEGER(cur_bin);
  const int* fb = INTEGER(fut_bin);
  const double* fv = REAL(fwd_vel);
  const double* bv = REAL(bwd_vel);
  const double* dl = REAL(disp_lim);
  const double* wt = REAL(sp_weights);

  NumericVector v_in(static_cast<R_xlen_t>(N), 0.0);
  NumericVector v_st(static_cast<R_xlen_t>(N), 0.0);
  NumericVector v_ex(static_cast<R_xlen_t>(N), 0.0);
  NumericVector v_tot(static_cast<R_xlen_t>(N), 0.0);
  NumericVector v_lo(static_cast<R_xlen_t>(N), 0.0);
  NumericVector v_ug(static_cast<R_xlen_t>(N), 0.0);
  NumericVector v_indeterminate(static_cast<R_xlen_t>(N), 0.0);
  NumericVector p_in(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector p_st(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector p_ex(static_cast<R_xlen_t>(N), NA_REAL);
  IntegerVector dom_cls(static_cast<R_xlen_t>(N), 0);

  double* pin = REAL(v_in); double* pst = REAL(v_st); double* pex = REAL(v_ex);
  double* ptot = REAL(v_tot); double* plo = REAL(v_lo); double* pug = REAL(v_ug);
  double* pindeterminate = REAL(v_indeterminate);
  double* qin = REAL(p_in); double* qst = REAL(p_st); double* qex = REAL(p_ex);
  int* pdom = INTEGER(dom_cls);

#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif

  // Per-cell aggregation (deterministic species summation order 0..S-1)
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1 && N >= 2048)
#endif
  for (int64_t ii = 0; ii < static_cast<int64_t>(N); ++ii) {
    size_t i = static_cast<size_t>(ii);
    double w_in = 0.0, w_st = 0.0, w_ex = 0.0, w_lo = 0.0, w_ug = 0.0, w_unknown = 0.0;
    for (int s = 0; s < S; ++s) {
      size_t off = static_cast<size_t>(s) * N + i;
      bool hc = (cb[off] != NA_INTEGER && cb[off] > 0);
      bool hf = (fb[off] != NA_INTEGER && fb[off] > 0);
      if (!hc && !hf) continue;
      double ws = wt[s];
      double vmax = dl[s];
      if ((hc && fb[off] == NA_INTEGER) || (hf && cb[off] == NA_INTEGER)) {
        w_unknown += ws;
      } else if (hc && hf) {
        w_in += ws;
      } else if (hc && !hf) {
        double vf = fv[off];
        if (std::isfinite(vf) && vf > 0.0 && vf <= vmax) w_st += ws;
        else w_lo += ws;
      } else {
        double vb = bv[off];
        if (std::isfinite(vb) && vb > 0.0 && vb <= vmax) w_ex += ws;
        else w_ug += ws;
      }
    }
    pin[i]  = w_in;
    pst[i]  = w_st;
    pex[i]  = w_ex;
    ptot[i] = w_in + w_st + w_ex;
    plo[i]  = w_lo;
    pug[i]  = w_ug;
    pindeterminate[i] = w_unknown;

    double w_all_ref = w_in + w_st + w_ex;
    if (w_all_ref > 0.0) {
      qin[i] = w_in / w_all_ref;
      qst[i] = w_st / w_all_ref;
      qex[i] = w_ex / w_all_ref;
    }
    // Dominant class: 0 = Unoccupied, 1 = In_situ, 2 = Stepping_stone, 3 = Ex_situ, 4 = Lost_isolated
    double vals[4] = { w_in, w_st, w_ex, w_lo };
    double best = 0.0;
    int cls = 0;
    for (int k = 0; k < 4; ++k) {
      if (vals[k] > best) { best = vals[k]; cls = k + 1; }
    }
    pdom[i] = cls == 0 && w_unknown > 0.0 ? 5 : cls;
  }

  // Per-species state cell counts (parallel across species)
  IntegerVector sp_in(S, 0), sp_st(S, 0), sp_ex(S, 0), sp_lo(S, 0), sp_ug(S, 0);
  IntegerVector sp_indeterminate(S, 0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1 && S >= 4)
#endif
  for (int s = 0; s < S; ++s) {
    int c_in = 0, c_st = 0, c_ex = 0, c_lo = 0, c_ug = 0, c_unknown = 0;
    double vmax = dl[s];
    size_t base = static_cast<size_t>(s) * N;
    for (size_t i = 0; i < N; ++i) {
      size_t off = base + i;
      bool hc = (cb[off] != NA_INTEGER && cb[off] > 0);
      bool hf = (fb[off] != NA_INTEGER && fb[off] > 0);
      if (!hc && !hf) continue;
      if ((hc && fb[off] == NA_INTEGER) || (hf && cb[off] == NA_INTEGER)) {
        ++c_unknown;
      } else if (hc && hf) {
        ++c_in;
      } else if (hc && !hf) {
        double vf = fv[off];
        if (std::isfinite(vf) && vf > 0.0 && vf <= vmax) ++c_st;
        else ++c_lo;
      } else {
        double vb = bv[off];
        if (std::isfinite(vb) && vb > 0.0 && vb <= vmax) ++c_ex;
        else ++c_ug;
      }
    }
    sp_in[s] = c_in; sp_st[s] = c_st; sp_ex[s] = c_ex; sp_lo[s] = c_lo; sp_ug[s] = c_ug;
    sp_indeterminate[s] = c_unknown;
  }

  return List::create(
    _["in_situ"]            = v_in,
    _["stepping_stone"]     = v_st,
    _["ex_situ"]            = v_ex,
    _["total_refugia"]      = v_tot,
    _["lost_isolated"]      = v_lo,
    _["uncolonizable_gain"] = v_ug,
    _["indeterminate"]      = v_indeterminate,
    _["in_situ_prop"]       = p_in,
    _["stepping_stone_prop"] = p_st,
    _["ex_situ_prop"]       = p_ex,
    _["dominant_class"]     = dom_cls,
    _["sp_in_situ"]         = sp_in,
    _["sp_stepping_stone"]  = sp_st,
    _["sp_ex_situ"]         = sp_ex,
    _["sp_lost_isolated"]   = sp_lo,
    _["sp_indeterminate"]   = sp_indeterminate,
    _["sp_uncolonizable"]   = sp_ug
  );
}

// 3. C++17 OpenMP Multi-Slice Climatic Deviation Rate (Owens & Guralnick 2019)
// Computes mean temporal deviation rate r_bar(i, v) = mean_k |x(i, v, k+1) - x(i, v, k)| / dt_k
// [[Rcpp::export(rng = false)]]
NumericMatrix climate_deviation_rate_cpp(List slice_mats,
                                         NumericVector dt_vec,
                                         int n_threads = 1) {
  const int T = slice_mats.size();
  if (T < 2) stop("At least 2 time slices are required.");
  if (dt_vec.size() != T - 1) stop("`dt_vec` length must equal `length(slice_mats) - 1`.");

  NumericMatrix m0 = slice_mats[0];
  const int N = m0.nrow();
  const int P = m0.ncol();
  std::vector<const double*> ptrs(static_cast<size_t>(T));
  for (int t = 0; t < T; ++t) {
    NumericMatrix mt = slice_mats[t];
    if (mt.nrow() != N || mt.ncol() != P) stop("All climate slices must share identical dimensions.");
    ptrs[static_cast<size_t>(t)] = REAL(mt);
  }
  const double* dt = REAL(dt_vec);
  for (int k = 0; k < T - 1; ++k) {
    if (!std::isfinite(dt[k]) || dt[k] <= 0.0) stop("All `dt_vec` intervals must be positive finite.");
  }

  NumericMatrix out(N, P);
  std::fill(out.begin(), out.end(), NA_REAL);
  double* op = REAL(out);
  const double inv_K = 1.0 / static_cast<double>(T - 1);

#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif

  for (int j = 0; j < P; ++j) {
    size_t col_off = static_cast<size_t>(j) * static_cast<size_t>(N);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1 && N >= 4096)
#endif
    for (int i = 0; i < N; ++i) {
      size_t idx = col_off + static_cast<size_t>(i);
      double prev = ptrs[0][idx];
      if (!std::isfinite(prev)) continue;
      bool ok = true;
      double acc = 0.0;
      for (int t = 1; t < T; ++t) {
        double cur_v = ptrs[static_cast<size_t>(t)][idx];
        if (!std::isfinite(cur_v)) { ok = false; break; }
        acc += std::abs(cur_v - prev) / dt[t - 1];
        prev = cur_v;
      }
      if (ok) op[idx] = acc * inv_K;
    }
  }
  return out;
}
