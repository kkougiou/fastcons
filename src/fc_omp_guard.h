#ifndef FASTCONS_OMP_GUARD_H
#define FASTCONS_OMP_GUARD_H

#include <Rcpp.h>
#include <atomic>
#include <cstdint>
#include <exception>
#include <limits>
#include <mutex>
#include <string>

namespace fc {

struct OmpExceptionGuard {
  std::atomic<bool> failed{false};
  std::mutex mtx;
  std::exception_ptr eptr{nullptr};

  inline bool has_error() const noexcept {
    return failed.load(std::memory_order_relaxed);
  }

  inline void capture() noexcept {
    try {
      std::lock_guard<std::mutex> lock(mtx);
      if (!eptr) {
        eptr = std::current_exception();
      }
    } catch (...) {
      // Never allow an exception to escape capture() inside an OpenMP region.
    }
    failed.store(true, std::memory_order_release);
  }

  inline void rethrow_if_error() const {
    if (failed.load(std::memory_order_acquire)) {
      if (eptr) {
        try {
          std::rethrow_exception(eptr);
        } catch (const std::exception& ex) {
          Rcpp::stop("%s", ex.what());
        } catch (...) {
          Rcpp::stop("Unknown C++ exception raised inside OpenMP parallel region.");
        }
      }
      Rcpp::stop("C++ exception raised inside OpenMP parallel region.");
    }
  }
};

inline size_t safe_mul_size(int64_t a, int64_t b, const char* ctx) {
  if (a < 0 || b < 0) {
    Rcpp::stop("%s: negative dimensions are not allowed.", ctx);
  }
  const uint64_t ua = static_cast<uint64_t>(a);
  const uint64_t ub = static_cast<uint64_t>(b);
  if (ua != 0ULL && ub > (std::numeric_limits<size_t>::max() / ua)) {
    Rcpp::stop("%s: dimension product overflows size_t.", ctx);
  }
  return static_cast<size_t>(ua * ub);
}

} // namespace fc

#endif // FASTCONS_OMP_GUARD_H
