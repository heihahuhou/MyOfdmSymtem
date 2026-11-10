// phy/lte/prach.cpp
#include "phy/lte/prach.h"

#include <cmath>
#include <limits>
#include <stdexcept>

#include "phy/dsp/fft.h"
#include "phy/nr/sequence.h"

namespace phy::lte {

PrachFormatInfo lte_prach_format(int format) {
  PrachFormatInfo f;
  f.format = format;
  switch (format) {
    case 0: f.n_zc = 839; f.total_samples = 7680; f.tot_subframes = 1; break;
    case 1: f.n_zc = 839; f.total_samples = 15360; f.tot_subframes = 2; break;
    case 2: f.n_zc = 839; f.total_samples = 15360; f.tot_subframes = 2; break;
    case 3: f.n_zc = 839; f.total_samples = 23040; f.tot_subframes = 3; break;
    case 4: f.n_zc = 139; f.total_samples = 7680; f.tot_subframes = 1; break;
    default: throw std::runtime_error("lte_prach_format: format must be 0..4");
  }
  return f;
}

void lte_prach_preamble(int n_zc, int u, int cv, cvec& out) {
  if (n_zc <= 0) throw std::runtime_error("lte_prach_preamble: n_zc must be positive");
  if (u < 1) throw std::runtime_error("lte_prach_preamble: root u must be >= 1");
  // x_u(n) = exp(-j*pi*u*n(n+1)/N_ZC), then a cyclic shift by cv.
  const double N = static_cast<double>(n_zc);
  const double piU = kPiD * static_cast<double>(u);
  out.resize(static_cast<std::size_t>(n_zc));
  for (int n = 0; n < n_zc; ++n) {
    const int m = (n + cv) % n_zc;
    const double phase = -piU * static_cast<double>(m) * static_cast<double>(m + 1) / N;
    out[static_cast<std::size_t>(n)] = cf(static_cast<float>(std::cos(phase)), static_cast<float>(std::sin(phase)));
  }
}

PrachDetectResult lte_prach_detect(int n_zc, int u, const cvec& rx_freq) {
  if (static_cast<int>(rx_freq.size()) != n_zc) throw std::runtime_error("lte_prach_detect: size mismatch");

  cvec ref;
  lte_prach_preamble(n_zc, u, 0, ref);
  std::vector<cf> refSpec(ref.begin(), ref.end());
  dsp::Fft fft(static_cast<std::size_t>(n_zc));
  fft.forward(refSpec.data());

  std::vector<cf> prod(static_cast<std::size_t>(n_zc));
  for (int k = 0; k < n_zc; ++k)
    prod[static_cast<std::size_t>(k)] = rx_freq[static_cast<std::size_t>(k)] * std::conj(refSpec[static_cast<std::size_t>(k)]);
  fft.inverse(prod.data());

  int best = 0;
  float bestMag = -1.f;
  double sum = 0.0;
  for (int n = 0; n < n_zc; ++n) {
    const float m = std::abs(prod[static_cast<std::size_t>(n)]);
    sum += m;
    if (m > bestMag) { bestMag = m; best = n; }
  }
  const float mean = static_cast<float>(sum / n_zc);

  PrachDetectResult r;
  r.peak = bestMag;
  r.noise = mean;
  r.detected = (mean > 0.f) && (bestMag > 4.f * mean);
  // peak lands at -(cv + ta) mod n_zc with the advance convention of zc generation
  const int total = (n_zc - best) % n_zc;
  r.cv = total;
  r.ta_samples = 0;
  return r;
}

}  // namespace phy::lte
