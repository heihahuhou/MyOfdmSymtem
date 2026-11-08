// phy/nr/modulation.cpp
#include "phy/nr/modulation.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace phy::nr {

// Constellation average-power normalization (so E[|s|^2]=1): QPSK 2, 16QAM 10, 64QAM 42, 256QAM 170
float qam_norm(Qam q) {
  switch (q) {
    case Qam::kQPSK: return 1.f / std::sqrt(2.f);
    case Qam::kQAM16: return 1.f / std::sqrt(10.f);
    case Qam::kQAM64: return 1.f / std::sqrt(42.f);
    case Qam::kQAM256: return 1.f / std::sqrt(170.f);
  }
  return 1.f;
}

namespace {

// PAM levels per axis = 2^(k), k = bps/2
int pam_bits(Qam q) { return qam_bits(q) / 2; }
int pam_levels(Qam q) { return 1 << pam_bits(q); }

// Gray mapping: k bits (MSB is the sign bit) -> integer level step before normalization.
//   sign bit: 0 -> +, 1 -> -
//   magnitude bits (remaining k-1 bits, MSB first): raw = magnitude bits as integer,
//     gray = raw ^ (raw>>1), level = 1 + 2*gray
inline float pam_level(uint32_t code, int k) {
  const uint32_t sign = (code >> (k - 1)) & 1u;
  const uint32_t mag_bits = code & ((1u << (k - 1)) - 1u);
  const uint32_t gray = mag_bits ^ (mag_bits >> 1);
  const float mag = 1.f + 2.f * static_cast<float>(gray);
  return sign ? -mag : mag;
}

// All levels (and codes) on one axis, for LLR use
struct AxisConstellation {
  int k = 1;
  std::vector<float> levels;   // already multiplied by the normalization factor
  std::vector<uint32_t> codes;
};

const AxisConstellation& axis_constellation(Qam q) {
  static AxisConstellation cache[4];
  static bool init[4] = {false, false, false, false};
  const int idx = (qam_bits(q) / 2) - 1;  // 0:QPSK, 1:16QAM, 2:64QAM, 3:256QAM
  if (!init[idx]) {
    const int k = pam_bits(q);
    const int nlev = pam_levels(q);
    const float nrm = qam_norm(q);
    cache[idx].k = k;
    cache[idx].levels.resize(static_cast<std::size_t>(nlev));
    cache[idx].codes.resize(static_cast<std::size_t>(nlev));
    for (int c = 0; c < nlev; ++c) {
      cache[idx].codes[static_cast<std::size_t>(c)] = static_cast<uint32_t>(c);
      cache[idx].levels[static_cast<std::size_t>(c)] = pam_level(static_cast<uint32_t>(c), k) * nrm;
    }
    init[idx] = true;
  }
  return cache[idx];
}

}  // namespace

Qam qam_from_string(const std::string& s) {
  std::string t;
  t.reserve(s.size());
  for (char c : s) t += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  if (t == "qpsk" || t == "4qam") return Qam::kQPSK;
  if (t == "16qam") return Qam::kQAM16;
  if (t == "64qam") return Qam::kQAM64;
  if (t == "256qam") return Qam::kQAM256;
  throw std::runtime_error("unknown modulation: " + s);
}

const char* qam_to_string(Qam q) {
  switch (q) {
    case Qam::kQPSK: return "QPSK";
    case Qam::kQAM16: return "16QAM";
    case Qam::kQAM64: return "64QAM";
    case Qam::kQAM256: return "256QAM";
  }
  return "?";
}

void qam_modulate(const bvec& bits, std::size_t n_sym, Qam q, cf* out, BitOrder order) {
  const int b = qam_bits(q);
  const int k = pam_bits(q);
  const float nrm = qam_norm(q);
  if (bits.size() < n_sym * static_cast<std::size_t>(b)) throw std::runtime_error("qam_modulate: not enough bits");

  for (std::size_t s = 0; s < n_sym; ++s) {
    uint32_t code_i = 0, code_q = 0;
    const std::size_t base = s * static_cast<std::size_t>(b);
    if (order == BitOrder::kBlockI) {
      for (int j = 0; j < k; ++j) code_i = (code_i << 1) | bits[base + static_cast<std::size_t>(j)];
      for (int j = 0; j < k; ++j) code_q = (code_q << 1) | bits[base + static_cast<std::size_t>(k + j)];
    } else {
      for (int j = 0; j < k; ++j) code_i = (code_i << 1) | bits[base + static_cast<std::size_t>(2 * j)];
      for (int j = 0; j < k; ++j) code_q = (code_q << 1) | bits[base + static_cast<std::size_t>(2 * j + 1)];
    }
    const float i = pam_level(code_i, k) * nrm;
    const float qv = pam_level(code_q, k) * nrm;
    out[s] = cf(i, qv);
  }
}

void qam_llr(const cf* in, std::size_t n_sym, Qam q, float noise_var, float* llr, BitOrder order) {
  const AxisConstellation& ax = axis_constellation(q);
  const int k = ax.k;
  const int b = 2 * k;
  if (noise_var <= 0.f) throw std::runtime_error("qam_llr: noise_var must be > 0");
  const float inv_nv = 1.f / noise_var;

  for (std::size_t s = 0; s < n_sym; ++s) {
    const float rv[2] = {in[s].real(), in[s].imag()};
    float axis_llr[2][4];

    for (int a = 0; a < 2; ++a) {
      const float r = rv[a];
      for (int bit = 0; bit < k; ++bit) {
        // this bit is bit position 'bit' of the code word (MSB first)
        float d0 = 1e30f, d1 = 1e30f;
        for (std::size_t c = 0; c < ax.levels.size(); ++c) {
          const float d = (r - ax.levels[c]) * (r - ax.levels[c]);
          const bool is_zero = ((ax.codes[c] >> (k - 1 - bit)) & 1u) == 0;
          if (is_zero) {
            if (d < d0) d0 = d;
          } else {
            if (d < d1) d1 = d;
          }
        }
        axis_llr[a][bit] = (d1 - d0) * inv_nv;
      }
    }

    for (int j = 0; j < k; ++j) {
      const std::size_t idx_i = (order == BitOrder::kBlockI) ? (s * static_cast<std::size_t>(b) + static_cast<std::size_t>(j))
                                                             : (s * static_cast<std::size_t>(b) + static_cast<std::size_t>(2 * j));
      const std::size_t idx_q = (order == BitOrder::kBlockI)
                                    ? (s * static_cast<std::size_t>(b) + static_cast<std::size_t>(k + j))
                                    : (s * static_cast<std::size_t>(b) + static_cast<std::size_t>(2 * j + 1));
      llr[idx_i] = axis_llr[0][j];
      llr[idx_q] = axis_llr[1][j];
    }
  }
}

}  // namespace phy::nr
