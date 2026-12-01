// phy/nr/prach.cpp
#include "phy/nr/prach.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "phy/dsp/fft.h"
#include "phy/nr/sequence.h"

namespace phy::nr {

PrachFormatInfo prach_format(const std::string& name, PrachRestrictedSet restricted) {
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
  f.restricted = restricted;
  f.n_shifts = static_cast<int>(prach_cyclic_shifts(f, 1).size());
  if (f.n_shifts == 0) f.n_shifts = f.L_ra / f.n_cs;  // fallback (unrestricted)
  return f;
}

// Multiplicative inverse of u modulo m, using the extended Euclidean algorithm.
// Returns p in [0, m) with (p*u) mod m == 1; requires gcd(u, m) == 1.
static int mod_inverse(int u, int m) {
  int t = 0, new_t = 1;
  int r = m, new_r = u % m;
  while (new_r != 0) {
    const int q = r / new_r;
    const int tmp_t = t - q * new_t;
    t = new_t;
    new_t = tmp_t;
    const int tmp_r = r - q * new_r;
    r = new_r;
    new_r = tmp_r;
  }
  if (r > 1) return -1;  // no inverse
  if (t < 0) t += m;
  return t;
}

std::vector<int> prach_cyclic_shifts(const PrachFormatInfo& f, int u) {
  const int L = f.L_ra;
  const int N = f.n_cs;

  if (f.restricted == PrachRestrictedSet::kUnrestricted) {
    std::vector<int> cv;
    const int n = L / N;
    cv.reserve(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) cv.push_back(i * N);
    return cv;
  }

  // d_u = min(p, L - p), p = u^{-1} mod L (the round-trip ambiguity distance).
  const int p = mod_inverse(u, L);
  if (p < 0) return {};
  int d_u = std::min(p, L - p);

  int n_shift_ra = 0, d_start = 0, n_group_ra = 0, n_shift_bar_ra = 0;

  if (f.restricted == PrachRestrictedSet::kTypeA) {
    if (N <= d_u && d_u < L / 3) {
      n_shift_ra = d_u / N;
      d_start = 2 * d_u + n_shift_ra * N;
      n_group_ra = L / d_start;
      n_shift_bar_ra = std::max((L - 2 * d_u - n_group_ra * d_start) / N, 0);
    }
  } else {  // type B
    if (N <= d_u && d_u < L / 5) {
      n_shift_ra = d_u / N;
      d_start = 2 * d_u + n_shift_ra * N;
      n_group_ra = L / d_start;
      n_shift_bar_ra = std::max((L - 2 * d_u - n_group_ra * d_start) / N, 0);
    } else if (L / 5 <= d_u && d_u <= (L - N) / 2) {
      n_shift_ra = (L - 2 * d_u) / N;
      d_start = L - 2 * d_u + n_shift_ra * N;
      n_group_ra = d_u / d_start;
      n_shift_bar_ra = std::min(std::max((d_u - n_group_ra * d_start) / N, 0), n_shift_ra);
    }
  }

  if (d_start == 0) return {};  // no cyclic shift available for this root under this set

  std::vector<int> cv;
  const int total = n_shift_ra * n_group_ra + n_shift_bar_ra;
  cv.reserve(static_cast<std::size_t>(total));
  for (int v = 0; v < total; ++v) {
    const int C = d_start * (v / n_shift_ra) + (v % n_shift_ra) * N;
    cv.push_back(C);
  }
  return cv;
}

void prach_preamble(const PrachFormatInfo& f, int u, int cv_idx, cvec& out) {
  if (f.restricted == PrachRestrictedSet::kUnrestricted) {
    const int shift = (cv_idx % std::max(f.n_shifts, 1)) * f.n_cs;
    zc_sequence(f.L_ra, u, shift, out);
    return;
  }
  const std::vector<int> cv = prach_cyclic_shifts(f, u);
  if (cv.empty()) throw std::runtime_error("prach_preamble: no cyclic shift for root under restricted set");
  const int shift = cv[static_cast<std::size_t>(cv_idx % static_cast<int>(cv.size()))];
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
  // shift whose residual timing falls inside the search window. The C_v list depends on the
  // restricted-set configuration (uniform for unrestricted, structured otherwise).
  const std::vector<int> cv_list = prach_cyclic_shifts(f, u);
  const int n_candidates = cv_list.empty() ? f.n_shifts : static_cast<int>(cv_list.size());
  const int total_s = (f.L_ra - best) % f.L_ra;
  int bestCv = 0;
  int bestTa = 0;
  int bestAbs = std::numeric_limits<int>::max();
  for (int c = 0; c < n_candidates; ++c) {
    const int s = cv_list.empty() ? c * f.n_cs : cv_list[static_cast<std::size_t>(c)];
    int d = s - total_s;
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
