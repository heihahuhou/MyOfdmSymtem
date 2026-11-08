// phy/dsp/fft.h
// FFT: self-contained radix-2 iterative implementation (power-of-two sizes), with a
// naive DFT fallback for non-power-of-two sizes.
// Backend extension point: FFTW/MKL/Intel IPP can be plugged in later (see docs/01_ARCHITECTURE.md).
#pragma once

#include <cstddef>
#include <vector>

#include "phy/common/types.h"

namespace phy::dsp {

class Fft {
 public:
  explicit Fft(std::size_t n);

  std::size_t size() const { return n_; }
  bool is_radix2() const { return pow2_; }

  void forward(cf* x) const;   // unnormalized forward: X[k] = sum x[n] e^{-j2pi kn/N}
  void inverse(cf* x) const;   // normalized inverse (scaled by 1/N)
  void forward(cvec& x) const { forward(x.data()); }
  void inverse(cvec& x) const { inverse(x.data()); }

 private:
  void naivedft(cf* x, bool forward) const;

  std::size_t n_;
  bool pow2_;
  std::vector<std::size_t> rev_;
  std::vector<cf> tw_;  // tw_[k] = e^{-j2pi k/N}, 0 <= k < N/2
};

// Map a zero-centered frequency index k in [-N/2, N/2) to an FFT bin index in [0, N)
inline int fftshift_index(int k, int n) {
  int idx = k + n / 2;
  idx %= n;
  if (idx < 0) idx += n;
  return idx;
}

}  // namespace phy::dsp
