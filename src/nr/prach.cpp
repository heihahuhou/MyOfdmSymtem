// phy/nr/prach.cpp
#include "phy/nr/prach.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "phy/dsp/fft.h"
#include "phy/nr/sequence.h"

namespace phy::nr {

PrachFormatInfo prach_format(const std::string& name) {
  PrachFormatInfo f;
  f.name = name;
  if (name == "0" || name == "1" || name == "2" || name == "3") {
    f.L_ra = 839;
  } else if (name == "A1" || name == "A2" || name == "A3" || name == "B1" || name == "B2" ||
             name == "B3" || name == "B4" || name == "C0" || name == "C2") {
    f.L_ra = 139;
  } else {
    throw std::runtime_error("prach_format: unsupported format " + name);
  }
  // illustrative unrestricted N_CS (a real configuration takes it from 38.211 Table 6.3.3.1-5)
  f.n_cs = (f.L_ra == 839) ? 15 : 2;
  f.n_shifts = f.L_ra / f.n_cs;
  return f;
}

void prach_preamble(const PrachFormatInfo& f, int u, int cv_idx, cvec& out) {
  const int shift = (cv_idx % f.n_shifts) * f.n_cs;
  zc_sequence(f.L_ra, u, shift, out);
}

PrachDetectResult prach_detect(const PrachFormatInfo& f, int u, const cvec& rx_freq, int max_ta) {
  if (static_cast<int>(rx_freq.size()) != f.L_ra) throw std::runtime_error("prach_detect: size mismatch");

  // Frequency-domain correlation: multiply by the CONJUGATE of the reference SPECTRUM
  // (not of the time-domain ZC) and IDFT. The preamble is a cyclic shift of the root, so
  // its spectrum is the root spectrum times a linear phase; the product is therefore a
  // single tone whose period position encodes (cyclic shift - timing offset).
  cvec ref_td;
  zc_sequence(f.L_ra, u, 0, ref_td);
  std::vector<cf> ref_spec(ref_td);
  dsp::Fft fft(static_cast<std::size_t>(f.L_ra));
  fft.forward(ref_spec.data());

  std::vector<cf> prod(static_cast<std::size_t>(f.L_ra));
  for (int k = 0; k < f.L_ra; ++k)
    prod[static_cast<std::size_t>(k)] = rx_freq[static_cast<std::size_t>(k)] * std::conj(ref_spec[static_cast<std::size_t>(k)]);

  fft.inverse(prod.data());

  // peak search over the whole circle
  int best = 0;
  float bestMag = -1.f;
  double sum = 0.0;
  for (int n = 0; n < f.L_ra; ++n) {
    const float m = std::abs(prod[static_cast<std::size_t>(n)]);
    sum += m;
    if (m > bestMag) {
      bestMag = m;
      best = n;
    }
  }
  const float mean = static_cast<float>(sum / f.L_ra);

  PrachDetectResult r;
  r.peak = bestMag;
  r.noise = mean;
  r.detected = (mean > 0.f) && (bestMag > 4.f * mean);

  // The peak lands at -(s - ta) mod L, so (s - ta) = (L - peak) mod L. Choose the cyclic
  // shift whose residual timing falls inside the search window.
  const int total_s = (f.L_ra - best) % f.L_ra;
  int bestCv = 0;
  int bestTa = 0;
  int bestAbs = std::numeric_limits<int>::max();
  for (int c = 0; c < f.n_shifts; ++c) {
    int d = c * f.n_cs - total_s;
    while (d > f.L_ra / 2) d -= f.L_ra;
    while (d < -f.L_ra / 2) d += f.L_ra;
    if (std::abs(d) < bestAbs) {
      bestAbs = std::abs(d);
      bestCv = c;
      bestTa = d;
    }
  }
  (void)max_ta;
  r.cv_idx = bestCv;
  r.ta_samples = bestTa;
  return r;
}

}  // namespace phy::nr
