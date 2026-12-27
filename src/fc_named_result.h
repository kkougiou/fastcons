// Adapted from fastbiodiv src/fb_named_result.h (GPL-3).
#ifndef FASTCONS_FC_NAMED_RESULT_H
#define FASTCONS_FC_NAMED_RESULT_H

#include <Rcpp.h>

namespace fc {

// Keep both vectors rooted while optional metrics are assembled on the R thread.
// Assign by position so adding a name never resizes the list during allocation.
class NamedResult {
 public:
  explicit NamedResult(R_xlen_t size) : values_(size), names_(size) {}

  NamedResult(const Rcpp::List& fixed, R_xlen_t extra)
      : NamedResult(fixed.size() + extra) {
    Rcpp::CharacterVector labels = fixed.names();
    for (; next_ < fixed.size(); ++next_) {
      values_[next_] = fixed[next_];
      names_[next_] = labels[next_];
    }
  }

  template <typename T>
  void add(const char* label, const T& value) {
    if (next_ >= values_.size()) Rcpp::stop("Too many result fields.");
    values_[next_] = value;
    names_[next_] = label;
    ++next_;
  }

  Rcpp::List finish() {
    if (next_ != values_.size()) Rcpp::stop("Missing result fields.");
    if (next_ > 0) values_.attr("names") = names_;
    return values_;
  }

 private:
  Rcpp::List values_;
  Rcpp::CharacterVector names_;
  R_xlen_t next_ = 0;
};

}  // namespace fc

#endif
