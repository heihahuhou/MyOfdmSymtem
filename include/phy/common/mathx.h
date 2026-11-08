// phy/common/mathx.h
// Numeric utilities: dB conversion, power-of-two alignment, Q function, theoretical BER reference curves.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>

#include "phy/common/types.h"

namespace phy::math {

inline float db2lin(float db) { return std::pow(10.f, db * 0.1f); }
inline float lin2db(float x) { return 10.f * std::log10(std::max(x, 1e-30f)); }

inline bool is_pow2(std::size_t n) { return n != 0 && (n & (n - 1)) == 0; }

inline std::size_t next_pow2(std::size_t n) {
  std::size_t p = 1;
  while (p < n) p <<= 1;
  return p;
}

inline std::size_t log2_ceil(std::size_t n) {
  std::size_t k = 0;
  while ((std::size_t{1} << k) < n) ++k;
  return k;
}

// Standard normal tail probability Q(x)
inline double qfunc(double x) { return 0.5 * std::erfc(x / std::sqrt(2.0)); }

// Theoretical BER of square M-QAM (Gray mapping) over AWGN (approximation, industry standard):
//   BER ~= (4/b)(1 - 1/sqrt(M)) * Q( sqrt( 3*EsN0 / (M-1) ) )
// Input esn0_db is the SNR per RE (symbol energy normalized to 1).
inline double qam_ber_awgn_theory(int bits_per_sym, double esn0_db) {
  const double M = static_cast<double>(1 << bits_per_sym);
  const double esn0 = std::pow(10.0, esn0_db / 10.0);
  const double coeff = (4.0 / static_cast<double>(bits_per_sym)) * (1.0 - 1.0 / std::sqrt(M));
  return coeff * qfunc(std::sqrt(3.0 * esn0 / (M - 1.0)));
}

// Zeroth-order modified Bessel function of the first kind I0(x); needed for 3GPP TDL/CDL Doppler PSD filtering (used by M1)
inline double bessel_i0(double x) {
  double sum = 1.0, term = 1.0;
  const double y = x * x * 0.25;
  for (int k = 1; k < 60; ++k) {
    term *= y / (static_cast<double>(k) * static_cast<double>(k));
    sum += term;
    if (term < 1e-16 * sum) break;
  }
  return sum;
}

}  // namespace phy::math
