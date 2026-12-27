#ifndef FASTCONS_CIRCUIT_SUPERPOSITION_H
#define FASTCONS_CIRCUIT_SUPERPOSITION_H

// Included inside fb_circ after CSRGraph. The factor uses the original
// symmetric pattern and never introduces fill outside that pattern.
class CircuitIC0 {
 public:
  const CSRGraph& graph;
  const int ground;
  const double scale;

  explicit CircuitIC0(const CSRGraph& input, int anchor)
    : graph(input), ground(anchor),
      scale(std::ldexp(1.0, std::clamp(
        -std::ilogb(*std::max_element(input.diag.begin(), input.diag.end())), -1022, 1022))),
      reverse(input.col_idx.size()), value(input.col_idx.size()),
      diagonal(input.n) {
    for (int u = 0; u < graph.n; ++u) {
      int previous = -1;
      for (size_t e = graph.row_ptr[u]; e < graph.row_ptr[u + 1]; ++e) {
        const int v = graph.col_idx[e];
        if (v <= previous || v == u || v < 0 || v >= graph.n) {
          Rcpp::stop("Circuit superposition requires sorted undirected adjacency.");
        }
        const auto first = graph.col_idx.begin() + graph.row_ptr[v];
        const auto last = graph.col_idx.begin() + graph.row_ptr[v + 1];
        const auto match = std::lower_bound(first, last, u);
        if (match == last || *match != u ||
            graph.edge_g[match - graph.col_idx.begin()] != graph.edge_g[e]) {
          Rcpp::stop("Circuit superposition requires symmetric edge conductances.");
        }
        reverse[e] = static_cast<size_t>(match - graph.col_idx.begin());
        previous = v;
      }
    }
  }

  bool factor(double shift) {
    std::fill(value.begin(), value.end(), 0.0);
    for (int u = 0; u < graph.n; ++u) {
      if (u == ground) continue;
      const double original = graph.diag[u] * scale;
      double pivot = original * (1.0 + shift);
      for (size_t e = graph.row_ptr[u]; e < graph.row_ptr[u + 1]; ++e) {
        const int v = graph.col_idx[e];
        if (v >= u) break;
        if (v == ground) continue;
        double entry = -graph.edge_g[e] * scale;
        size_t left = graph.row_ptr[u];
        size_t right = graph.row_ptr[v];
        while (left < e && right < graph.row_ptr[v + 1]) {
          const int a = graph.col_idx[left];
          const int b = graph.col_idx[right];
          if (b >= v) break;
          if (a == b) {
            entry -= value[left] * value[right];
            ++left;
            ++right;
          } else if (a < b) {
            ++left;
          } else {
            ++right;
          }
        }
        value[e] = entry / diagonal[v];
        value[reverse[e]] = value[e];
        pivot -= value[e] * value[e];
      }
      const double floor = std::max(std::numeric_limits<double>::min(),
                                    32.0 * std::numeric_limits<double>::epsilon() * original);
      if (!std::isfinite(pivot) || pivot <= 0.0) return false;
      diagonal[u] = std::sqrt(std::max(pivot, floor));
    }
    return true;
  }

  void apply(const std::vector<double>& rhs, std::vector<double>& out) const noexcept {
    out[ground] = 0.0;
    for (int u = 0; u < graph.n; ++u) {
      if (u == ground) continue;
      double adjusted = rhs[u];
      for (size_t e = graph.row_ptr[u]; e < graph.row_ptr[u + 1]; ++e) {
        const int v = graph.col_idx[e];
        if (v >= u) break;
        adjusted -= value[e] * out[v];
      }
      out[u] = adjusted / diagonal[u];
    }
    for (int u = graph.n - 1; u >= 0; --u) {
      if (u == ground) continue;
      double adjusted = out[u];
      for (size_t e = graph.row_ptr[u + 1]; e > graph.row_ptr[u];) {
        --e;
        const int v = graph.col_idx[e];
        if (v <= u) break;
        adjusted -= value[e] * out[v];
      }
      out[u] = adjusted / diagonal[u];
    }
  }

 private:
  std::vector<size_t> reverse;
  std::vector<double> value;
  std::vector<double> diagonal;
};

// Portable IEEE-754 double-double (106-bit mantissa, 16 bytes) for compensated
// voltage accumulation and Kirchhoff residual sums. Preserves full accuracy on
// platforms where long double is binary64 (e.g. macOS arm64 and Valgrind).
struct DoubleDouble {
  double hi = 0.0;
  double lo = 0.0;

  constexpr DoubleDouble() noexcept = default;
  constexpr explicit DoubleDouble(double x) noexcept : hi(x), lo(0.0) {}
  constexpr DoubleDouble(double h, double l) noexcept : hi(h), lo(l) {}

  static inline DoubleDouble two_sum(double a, double b) noexcept {
    const double s = a + b;
    const double v = s - a;
    const double e = (a - (s - v)) + (b - v);
    return DoubleDouble(s, e);
  }

  static inline DoubleDouble quick_two_sum(double a, double b) noexcept {
    const double s = a + b;
    const double e = b - (s - a);
    return DoubleDouble(s, e);
  }

  static inline DoubleDouble two_prod(double a, double b) noexcept {
    const double p = a * b;
    const double e = std::fma(a, b, -p);
    return DoubleDouble(p, e);
  }

  inline double to_double() const noexcept { return hi + lo; }
  inline bool is_finite() const noexcept { return std::isfinite(hi) && std::isfinite(lo); }

  inline DoubleDouble operator-() const noexcept { return DoubleDouble(-hi, -lo); }

  inline DoubleDouble operator+(const DoubleDouble& o) const noexcept {
    const DoubleDouble s = two_sum(hi, o.hi);
    const DoubleDouble t = two_sum(lo, o.lo);
    const DoubleDouble c = quick_two_sum(s.hi, s.lo + t.hi);
    return quick_two_sum(c.hi, c.lo + t.lo);
  }

  inline DoubleDouble operator-(const DoubleDouble& o) const noexcept {
    return *this + (-o);
  }

  inline DoubleDouble& operator+=(const DoubleDouble& o) noexcept {
    *this = *this + o;
    return *this;
  }

  inline DoubleDouble operator*(double s) const noexcept {
    const DoubleDouble p = two_prod(hi, s);
    return quick_two_sum(p.hi, p.lo + lo * s);
  }

  inline bool operator<(const DoubleDouble& o) const noexcept {
    return (hi < o.hi) || (hi == o.hi && lo < o.lo);
  }

  inline bool operator<=(const DoubleDouble& o) const noexcept {
    return (hi < o.hi) || (hi == o.hi && lo <= o.lo);
  }
};

struct CircuitBasis {
  std::vector<int> terminals;
  std::vector<DoubleDouble> voltage;
  std::vector<double> residual;
  std::vector<int> iterations;
  double scale = 1.0;

  const DoubleDouble* at(int index, int n) const noexcept {
    return voltage.data() + static_cast<size_t>(index) * n;
  }

  int index(int cell) const noexcept {
    return static_cast<int>(std::lower_bound(terminals.begin(), terminals.end(), cell) - terminals.begin());
  }
};

struct CircuitICWorkspace {
  std::vector<double> r, z, p, Ap;
  explicit CircuitICWorkspace(int n) : r(n), z(n), p(n), Ap(n) {}
};

static void solve_circuit_basis(const CircuitIC0& factor, int source, double tol,
                                int max_iter, CircuitICWorkspace& work, DoubleDouble* voltage,
                                double& residual, int& iterations) noexcept {
  const auto& graph = factor.graph;
  const int n = graph.n;
  const int ground = factor.ground;
  if (source == ground) return;
  const auto dot = [n](const std::vector<double>& x, const std::vector<double>& y) {
    double total = 0.0;
    for (int i = 0; i < n; ++i) total += x[i] * y[i];
    return total;
  };
  std::fill(work.r.begin(), work.r.end(), 0.0);
  work.r[source] = 1.0;
  factor.apply(work.r, work.z);
  std::copy(work.z.begin(), work.z.end(), work.p.begin());
  double rho = dot(work.r, work.z);
  residual = 1.0;
  while (iterations < max_iter && std::isfinite(rho) && rho > 0.0) {
    for (int u = 0; u < n; ++u) {
      if (u == ground) continue;
      double result = 0.0;
      for (size_t e = graph.row_ptr[u]; e < graph.row_ptr[u + 1]; ++e) {
        result += (graph.edge_g[e] * factor.scale) * (work.p[u] - work.p[graph.col_idx[e]]);
      }
      work.Ap[u] = result;
    }
    const double curvature = dot(work.p, work.Ap);
    if (!std::isfinite(curvature) || curvature <= 0.0) break;
    const double step = rho / curvature;
    double error = 0.0;
    for (int u = 0; u < n; ++u) {
      if (u == ground) continue;
      // Retain small within-island voltage differences in the presence of
      // a large shared voltage offset across a high-resistance strip.
      voltage[u] += DoubleDouble::two_prod(step, work.p[u]);
      work.r[u] -= step * work.Ap[u];
      error = std::max(error, std::fabs(work.r[u]));
    }
    ++iterations;
    const bool refresh = error <= tol || iterations % 200 == 0 || iterations == max_iter;
    if (refresh) {
      // Include the sink in the full Kirchhoff residual. Edge differences
      // avoid cancelling diagonal and off-diagonal terms at a barrier.
      double max_error = 0.0;
      for (int u = 0; u < n; ++u) {
        DoubleDouble result;
        for (size_t e = graph.row_ptr[u]; e < graph.row_ptr[u + 1]; ++e) {
          const DoubleDouble difference = voltage[u] - voltage[graph.col_idx[e]];
          result += difference * (graph.edge_g[e] * factor.scale);
        }
        const DoubleDouble target(static_cast<double>((u == source) - (u == ground)));
        if (!result.is_finite()) {
          residual = std::numeric_limits<double>::infinity();
          return;
        }
        const double delta = (target - result).to_double();
        max_error = std::max(max_error, std::fabs(delta));
        if (u != ground) work.r[u] = delta;
      }
      residual = max_error;
      if (residual <= tol) return;
    }
    factor.apply(work.r, work.z);
    const double next = dot(work.r, work.z);
    const double beta = refresh ? 0.0 : next / rho;
    for (int u = 0; u < n; ++u) work.p[u] = work.z[u] + beta * work.p[u];
    rho = next;
  }
}

static bool build_circuit_basis(const CSRGraph& graph, CircuitBasis& basis,
                                double tol, int max_iter, int n_threads) {
  const int count = static_cast<int>(basis.terminals.size());
  CircuitIC0 factor(graph, basis.terminals.back());
  if (!factor.factor(0.0) && !factor.factor(1e-8)) return false;
  basis.scale = factor.scale;
  basis.voltage.resize(static_cast<size_t>(count) * graph.n);
  basis.residual.resize(count);
  basis.iterations.resize(count);
  int workers = 1;
#ifdef _OPENMP
  workers = std::min(n_threads, count - 1);
#else
  (void)n_threads;
#endif
  std::vector<CircuitICWorkspace> workspace;
  workspace.reserve(workers);
  for (int i = 0; i < workers; ++i) workspace.emplace_back(graph.n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(workers) if(workers > 1)
#endif
  for (int i = 0; i < count - 1; ++i) {
    int thread = 0;
#ifdef _OPENMP
    thread = omp_get_thread_num();
#endif
    solve_circuit_basis(factor, basis.terminals[i], 0.5 * tol, max_iter,
                        workspace[thread], basis.voltage.data() + static_cast<size_t>(i) * graph.n,
                        basis.residual[i], basis.iterations[i]);
  }
  return std::all_of(basis.residual.begin(), basis.residual.end(),
                     [tol](double value) { return value <= 0.5 * tol; });
}

static void sum_superposed_currents(const CSRGraph& graph, const CircuitBasis& basis,
                                    const std::vector<int>& sources, const std::vector<int>& targets,
                                    bool pairwise, std::vector<double>& current) {
  current.assign(graph.n, 0.0);
  std::vector<int> source_count(graph.n), target_count(graph.n);
  std::vector<DoubleDouble> left(sources.size()), right(targets.size());
  for (int index : sources) ++source_count[basis.terminals[index]];
  for (int index : targets) ++target_count[basis.terminals[index]];
  for (int u = 0; u < graph.n; ++u) {
    const double source = source_count[u], target = target_count[u];
    const double injections = pairwise ? source * (sources.size() - source) :
      source * (targets.size() - target) + target * (sources.size() - source);
    current[u] += 0.5 * injections;
    for (size_t e = graph.row_ptr[u]; e < graph.row_ptr[u + 1]; ++e) {
      const int v = graph.col_idx[e];
      if (v <= u) continue;
      for (size_t i = 0; i < sources.size(); ++i) {
        const DoubleDouble* potential = basis.at(sources[i], graph.n);
        left[i] = potential[u] - potential[v];
      }
      std::sort(left.begin(), left.end());
      DoubleDouble difference;
      if (pairwise) {
        // This order-statistic sum equals all unordered pair differences.
        for (size_t i = 0; i < left.size(); ++i) {
          const double coeff =
              2.0 * static_cast<double>(i) - static_cast<double>(left.size()) + 1.0;
          difference += left[i] * coeff;
        }
      } else {
        for (size_t i = 0; i < targets.size(); ++i) {
          const DoubleDouble* potential = basis.at(targets[i], graph.n);
          right[i] = potential[u] - potential[v];
        }
        std::sort(right.begin(), right.end());
        DoubleDouble remaining, prefix;
        for (const DoubleDouble& value : right) remaining += value;
        size_t next = 0;
        for (const DoubleDouble& value : left) {
          while (next < right.size() && right[next] <= value) {
            remaining = remaining - right[next];
            prefix += right[next];
            ++next;
          }
          difference += (value * static_cast<double>(next) - prefix) +
            (remaining - value * static_cast<double>(right.size() - next));
        }
      }
      const double contribution = 0.5 * (graph.edge_g[e] * basis.scale) *
                                  std::max(0.0, difference.to_double());
      current[u] += contribution;
      current[v] += contribution;
    }
  }
}

#endif
