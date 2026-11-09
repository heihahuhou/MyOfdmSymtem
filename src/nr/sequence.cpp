// phy/nr/sequence.cpp
#include "phy/nr/sequence.h"

#include <cmath>
#include <stdexcept>

namespace phy::nr {

namespace {
constexpr std::size_t kNc = 1600;  // TS 38.211 5.2.1
constexpr std::uint32_t kMask = (1u << 31) - 1u;

inline std::uint32_t step(std::uint32_t s, std::uint32_t fb) { return ((s >> 1) | (fb << 30)) & kMask; }
}  // namespace

void GoldSequence::reset(std::uint32_t c_init) {
  x1_ = 1u;                       // x1(0)=1, x1(1..30)=0
  x2_ = c_init & kMask;           // x2(0..30) = bits of c_init
  // advance Nc steps
  for (std::size_t n = 0; n < kNc; ++n) {
    x1_ = step(x1_, (x1_ ^ (x1_ >> 3)) & 1u);
    x2_ = step(x2_, (x2_ ^ (x2_ >> 1) ^ (x2_ >> 2) ^ (x2_ >> 3)) & 1u);
  }
}

std::uint8_t GoldSequence::next() {
  const std::uint8_t c = static_cast<std::uint8_t>((x1_ ^ x2_) & 1u);
  x1_ = step(x1_, (x1_ ^ (x1_ >> 3)) & 1u);
  x2_ = step(x2_, (x2_ ^ (x2_ >> 1) ^ (x2_ >> 2) ^ (x2_ >> 3)) & 1u);
  return c;
}

void GoldSequence::generate(std::uint8_t* out, std::size_t n) {
  for (std::size_t i = 0; i < n; ++i) out[i] = next();
}

void GoldSequence::advance(std::size_t n) {
  for (std::size_t i = 0; i < n; ++i) next();
}

void nr_scramble(bvec& bits, std::uint32_t c_init) {
  GoldSequence seq(c_init);
  for (auto& b : bits) b ^= seq.next();
}

void zc_sequence(int n_zc, int u, int cv, cvec& out) {
  if (n_zc <= 0) throw std::runtime_error("zc_sequence: n_zc must be > 0");
  out.resize(static_cast<std::size_t>(n_zc));
  const double N = static_cast<double>(n_zc);
  const double pi_u = kPiD * static_cast<double>(u);
  const bool odd = (n_zc & 1) != 0;
  for (int n = 0; n < n_zc; ++n) {
    int i = (n + cv) % n_zc;
    if (i < 0) i += n_zc;
    const double x = static_cast<double>(i);
    const double phase = odd ? (-pi_u * x * (x + 1.0) / N) : (-pi_u * x * x / N);
    out[static_cast<std::size_t>(n)] = cf(static_cast<float>(std::cos(phase)), static_cast<float>(std::sin(phase)));
  }
}

}  // namespace phy::nr
