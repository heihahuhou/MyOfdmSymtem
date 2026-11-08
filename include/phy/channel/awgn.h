// phy/channel/awgn.h
// AWGN channel: add CN(0, noise_var) to each complex sample.
// Convention: constellations are normalized to E[|s|^2]=1, so the relationship between
// per-RE SNR (dB) and the complex noise variance is:
//   noise_var = 10^(-snr_db/10)
#pragma once

#include <cmath>

#include "phy/common/mathx.h"
#include "phy/common/random.h"
#include "phy/common/types.h"

namespace phy::ch {

inline void add_awgn(cvec& x, float noise_var, rnd::Rng& rng) {
  const float sigma = std::sqrt(0.5f * noise_var);  // real/imag each carry half the power
  for (auto& v : x) v += cf(sigma * rng.gauss(), sigma * rng.gauss());
}

inline void add_awgn(cf* x, std::size_t n, float noise_var, rnd::Rng& rng) {
  const float sigma = std::sqrt(0.5f * noise_var);
  for (std::size_t i = 0; i < n; ++i) x[i] += cf(sigma * rng.gauss(), sigma * rng.gauss());
}

// Noise variance from target SNR (dB)
inline float noise_var_from_snr_db(float snr_db) { return math::db2lin(-snr_db); }

// [KEY CONVERSION] time-domain vs per-RE noise variance.
// OFDM modulation uses a 1/N IFFT and demodulation an unnormalized FFT, hence
//   Y[k] = sum_n (x[n] + w[n]) e^{-j2pi kn/N}
// A time-domain noise variance sigma_t^2 becomes N_fft * sigma_t^2 on the RE.
// Therefore, to get an RE noise variance sigma_re^2, add sigma_t^2 = sigma_re^2 / N_fft
// in the time domain.
// (Pitfall actually hit: adding sigma_t^2 = sigma_re^2 directly makes BER ~0.5 at every
//  SNR, which looks like a dead link.)
inline float time_noise_from_re_noise(float re_noise_var, int n_fft) {
  return re_noise_var / static_cast<float>(n_fft);
}

}  // namespace phy::ch
