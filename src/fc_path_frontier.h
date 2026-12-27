#ifndef FASTCONS_PATH_FRONTIER_H
#define FASTCONS_PATH_FRONTIER_H

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <queue>
#include <tuple>
#include <vector>

namespace fcv2 {

using std::size_t;
using std::uint32_t;

// The distance limit can make a more costly but shorter path to a node
// necessary. Keep nondominated labels only when that limit can bind.
class PathFrontier {
 public:
  PathFrontier(size_t cells, bool bounded)
    : bounded_(bounded), stamp_(cells), head_(bounded ? cells : 0),
      best_(bounded ? 0 : cells), length_(bounded ? 0 : cells) {}

  void reset() {
    while (!queue_.empty()) queue_.pop();
    labels_.clear();
    if (++generation_ == 0) {
      std::fill(stamp_.begin(), stamp_.end(), 0);
      generation_ = 1;
    }
  }

  bool offer(size_t cell, double cost, double length) {
    const bool seen = stamp_[cell] == generation_;
    if (!bounded_) {
      if (seen && (cost > best_[cell] || (cost == best_[cell] && length >= length_[cell]))) return false;
      stamp_[cell] = generation_;
      best_[cell] = cost;
      length_[cell] = length;
      queue_.emplace(cost, cell, length, none);
      return true;
    }
    const size_t head = seen ? head_[cell] : none;
    for (size_t id = head; id != none; id = labels_[id].next) {
      const Label& label = labels_[id];
      if (label.live && label.cost <= cost && label.length <= length) return false;
    }
    size_t kept = none;
    for (size_t id = head; id != none;) {
      Label& label = labels_[id];
      const size_t next = label.next;
      if (cost <= label.cost && length <= label.length) {
        label.live = false;
      } else {
        label.next = kept;
        kept = id;
      }
      id = next;
    }
    stamp_[cell] = generation_;
    head_[cell] = labels_.size();
    labels_.push_back({cost, length, kept, true});
    queue_.emplace(cost, cell, length, head_[cell]);
    return true;
  }

  bool pop(size_t& cell, double& cost, double& length) {
    while (!queue_.empty()) {
      const auto [candidate_cost, candidate_cell, candidate_length, id] = queue_.top();
      queue_.pop();
      if (bounded_ ? !labels_[id].live :
          candidate_cost != best_[candidate_cell] || candidate_length != length_[candidate_cell]) continue;
      cell = candidate_cell;
      cost = candidate_cost;
      length = candidate_length;
      return true;
    }
    return false;
  }

 private:
  static constexpr size_t none = std::numeric_limits<size_t>::max();
  struct Label { double cost, length; size_t next; bool live; };
  using QueueNode = std::tuple<double, size_t, double, size_t>;
  bool bounded_;
  uint32_t generation_ = 0;
  std::vector<uint32_t> stamp_;
  std::vector<size_t> head_;
  std::vector<double> best_, length_;
  std::vector<Label> labels_;
  std::priority_queue<QueueNode, std::vector<QueueNode>, std::greater<QueueNode>> queue_;
};

} // namespace fcv2

#endif
