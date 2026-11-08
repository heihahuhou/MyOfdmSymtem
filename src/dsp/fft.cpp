// phy/dsp/fft.cpp
#include "phy/dsp/fft.h"

#include <cmath>
#include <stdexcept>

#include "phy/common/mathx.h"

namespace phy::dsp {

Fft::Fft(std::size_t n) : n_(n), pow2_(math::is_pow2(n)) {
  if (n_ == 0) throw std::runtime_error("Fft: size must be > 0");
  if (!pow2_) return;  // non-power-of-two uses the naive path; skip twiddle precompute

  rev_.resize(n_);
  const std::size_t bits = math::log2_ceil(n_);
  for (std::size_t i = 0; i < n_; ++i) {
    std::size_t r = 0;
    for (std::size_t b = 0; b < bits; ++b)
      if (i & (std::size_t{1} << b)) r |= std::size_t{1} << (bits - 1 - b);
    rev_[i] = r;
  }

  tw_.resize(n_ / 2);
  const double w = -2.0 * kPiD / static_cast<double>(n_);
  for (std::size_t k = 0; k < n_ / 2; ++k) {
    tw_[k] = cf(static_cast<float>(std::cos(w * static_cast<double>(k))),
                static_cast<float>(std::sin(w * static_cast<double>(k))));
  }
}

void Fft::forward(cf* x) const {
  if (!pow2_) {
    naivedft(x, true);
    return;
  }
  // bit-reversal permutation
  for (std::size_t i = 0; i < n_; ++i) {
    const std::size_t j = rev_[i];
    if (j > i) std::swap(x[i], x[j]);
  }
  // butterflies
  for (std::size_t len = 2; len <= n_; len <<= 1) {
    const std::size_t half = len >> 1;
    const std::size_t step = n_ / len;
    for (std::size_t i = 0; i < n_; i += len) {
      for (std::size_t k = 0; k < half; ++k) {
        const cf w = tw_[k * step];
        const cf u = x[i + k];
        const cf v = x[i + k + half] * w;
        x[i + k] = u + v;
        x[i + k + half] = u - v;
      }
    }
  }
}

void Fft::inverse(cf* x) const {
  if (!pow2_) {
    naivedft(x, false);
    return;
  }
  for (std::size_t i = 0; i < n_; ++i) x[i] = std::conj(x[i]);
  forward(x);
  const float scale = 1.f / static_cast<float>(n_);
  for (std::size_t i = 0; i < n_; ++i) x[i] = std::conj(x[i]) * scale;
}

void Fft::naivedft(cf* x, bool fwd) const {
  std::vector<cf> out(n_);
  const double sign = fwd ? -1.0 : 1.0;
  const double w0 = sign * 2.0 * kPiD / static_cast<double>(n_);
  for (std::size_t k = 0; k < n_; ++k) {
    cf acc(0.f, 0.f);
    for (std::size_t n = 0; n < n_; ++n) {
      const double ang = w0 * static_cast<double>(k) * static_cast<double>(n);
      acc += x[n] * cf(static_cast<float>(std::cos(ang)), static_cast<float>(std::sin(ang)));
    }
    out[k] = fwd ? acc : acc / static_cast<float>(n_);
  }
  for (std::size_t i = 0; i < n_; ++i) x[i] = out[i];
}

}  // namespace phy::dsp
