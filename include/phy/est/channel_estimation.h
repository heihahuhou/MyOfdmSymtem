// phy/est/channel_estimation.h
// M1 channel estimation / equalization primitives:
//   - LS estimate at pilot REs
//   - linear frequency interpolation (type-1 comb-2 pilots on even subcarriers)
//   - 1-tap MMSE equalizer with per-RE effective noise variance
// Header-only for now; will gain 2D (time) interpolation and LMMSE smoothing later.
#pragma once

#include <cmath>
#include <stdexcept>

#include "phy/common/types.h"

namespace phy::est {

inline void ls_estimate(const cvec& rx_pilots, const cvec& tx_pilots, cvec& h_pilots) {
  if (rx_pilots.size() != tx_pilots.size()) throw std::runtime_error("ls_estimate: size mismatch");
  h_pilots.resize(rx_pilots.size());
  for (std::size_t i = 0; i < rx_pilots.size(); ++i) h_pilots[i] = rx_pilots[i] / tx_pilots[i];
}

// Frequency-domain moving-average smoothing across adjacent pilot estimates.
// Motivation: a raw LS estimate carries the pilot noise directly (about 3 dB loss vs
// perfect CSI on AWGN). Averaging W neighbouring pilots in frequency cuts the estimate
// noise by ~sqrt(W) while introducing bias proportional to the channel's frequency
// selectivity -- the classic smoothing tradeoff. window <= 1 disables smoothing.
inline void moving_average_frequency(const cvec& in, int window, cvec& out) {
  const std::size_t n = in.size();
  out.resize(n);
  if (window <= 1 || n == 0) {
    out = in;
    return;
  }
  const int half = window / 2;
  for (std::size_t i = 0; i < n; ++i) {
    cf acc(0.f, 0.f);
    int cnt = 0;
    for (int d = -half; d <= half; ++d) {
      const long j = static_cast<long>(i) + d;
      if (j < 0 || j >= static_cast<long>(n)) continue;
      acc += in[static_cast<std::size_t>(j)];
      ++cnt;
    }
    out[i] = acc / static_cast<float>(cnt);
  }
}

// h_even has n_sc/2 entries (pilots on even subcarriers); produce h_all of length n_sc
// by linear interpolation for the odd subcarriers.
inline void interp_frequency_even(const cvec& h_even, cvec& h_all) {
  const std::size_t half = h_even.size();
  const std::size_t n_sc = half * 2;
  h_all.resize(n_sc);
  for (std::size_t m = 0; m < half; ++m) {
    h_all[2 * m] = h_even[m];
    const cf right = (m + 1 < half) ? h_even[m + 1] : h_even[m];
    h_all[2 * m + 1] = 0.5f * (h_even[m] + right);
  }
}

// 1-tap MMSE: out = conj(h)*rx / (|h|^2 + noise_var).
// eff_noise_var[i] = noise_var / |h[i]|^2 (approximate post-equalization noise per RE,
// used to feed the soft demodulator).
inline void equalize_mmse(const cvec& h, const cvec& rx, float noise_var, cvec& out, fvec& eff_noise_var) {
  if (h.size() != rx.size()) throw std::runtime_error("equalize_mmse: size mismatch");
  out.resize(rx.size());
  eff_noise_var.resize(rx.size());
  for (std::size_t i = 0; i < rx.size(); ++i) {
    const float h2 = std::norm(h[i]);
    const float denom = h2 + noise_var;
    out[i] = std::conj(h[i]) * rx[i] / denom;
    eff_noise_var[i] = noise_var / std::max(h2, 1e-12f);
  }
}

// 1-tap ZF: out = rx / h.
inline void equalize_zf(const cvec& h, const cvec& rx, cvec& out) {
  if (h.size() != rx.size()) throw std::runtime_error("equalize_zf: size mismatch");
  out.resize(rx.size());
  for (std::size_t i = 0; i < rx.size(); ++i) out[i] = rx[i] / h[i];
}

}  // namespace phy::est
