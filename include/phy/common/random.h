// phy/common/random.h
// Random numbers: 64-bit Mersenne Twister, reproducible with a fixed seed (reproducibility is a hard requirement for the simulation platform).
#pragma once

#include <cstdint>
#include <random>

#include "phy/common/types.h"

namespace phy::rnd {

class Rng {
 public:
  explicit Rng(std::uint64_t seed = 0x5EED5EEDULL) : gen_(seed) {}

  void seed(std::uint64_t s) { gen_.seed(s); }

  float uniform() { return uni_(gen_); }          // [0,1)
  float gauss() { return gauss_(gen_); }          // N(0,1)
  cf cgauss() { return cf(gauss(), gauss()); }    // CN(0,1)

  void random_bits(bvec& out, std::size_t n) {
    out.resize(n);
    const std::size_t words = (n + 63) / 64;
    std::size_t idx = 0;
    for (std::size_t w = 0; w < words; ++w) {
      const std::uint64_t r = gen_();
      std::uint64_t mask = r;
      for (int b = 0; b < 64 && idx < n; ++b, mask >>= 1) out[idx++] = static_cast<std::uint8_t>(mask & 1u);
    }
  }

 private:
  std::mt19937_64 gen_;
  std::uniform_real_distribution<float> uni_{0.f, 1.f};
  std::normal_distribution<float> gauss_{0.f, 1.f};
};

}  // namespace phy::rnd
