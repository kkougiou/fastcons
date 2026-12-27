#ifndef FASTCONS_PACKED_WORDS_H
#define FASTCONS_PACKED_WORDS_H

#include <cstddef>
#include <cstdint>
#include <cstring>

namespace fc {

// Non-owning view of fastnulls' cell_major_u64_le layout.
class PackedWords {
 public:
  explicit PackedWords(const unsigned char* bytes) noexcept : bytes_(bytes) {}

  PackedWords operator+(std::size_t index) const noexcept {
    return PackedWords(bytes_ + sizeof(std::uint64_t) * index);
  }

  std::uint64_t operator[](std::size_t index) const noexcept {
    std::uint64_t word;
    std::memcpy(&word, bytes_ + sizeof(word) * index, sizeof(word));
    const std::uint16_t one = 1U;
    unsigned char first;
    std::memcpy(&first, &one, sizeof(first));
    if (first == 1) return word;
    word = ((word & 0x00ff00ff00ff00ffULL) << 8) | ((word >> 8) & 0x00ff00ff00ff00ffULL);
    word = ((word & 0x0000ffff0000ffffULL) << 16) | ((word >> 16) & 0x0000ffff0000ffffULL);
    return (word << 32) | (word >> 32);
  }

 private:
  const unsigned char* bytes_;
};

} // namespace fc

#endif
