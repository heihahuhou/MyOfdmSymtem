// phy/nr/modulation.cpp
#include "phy/nr/modulation.h"

#include <algorithm>
#include <array>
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

// Compile-time axis constellation: NLEV = 2^k levels per axis, K = k bits per axis.
// Making NLEV/K compile-time lets GCC fully unroll and auto-vectorize the LLR
// min-search (the runtime-sized std::vector version blocked both).
template <int K>
struct AxisConstellation {
  static constexpr int kLevels = 1 << K;
  static constexpr int kHalf = kLevels / 2;
  std::array<float, kLevels> levels{};                          // normalized, code order
  std::array<std::array<float, kHalf>, K> zero_levels{};        // per bit: levels whose code bit = 0
  std::array<std::array<float, kHalf>, K> one_levels{};         // per bit: levels whose code bit = 1
};

template <int K>
const AxisConstellation<K>& axis_constellation() {
  static AxisConstellation<K> cache = [] {
    AxisConstellation<K> c;
    const float nrm = qam_norm(static_cast<Qam>(2 * K));  // bps = 2k -> Qam enum value
    std::array<int, K> n0{}, n1{};                       // fill counters (min is order-independent)
    for (int code = 0; code < c.kLevels; ++code) {
      const float lev = pam_level(static_cast<uint32_t>(code), K) * nrm;
      c.levels[static_cast<std::size_t>(code)] = lev;
      for (int bit = 0; bit < K; ++bit) {
        const int zi = (code >> (K - 1 - bit)) & 1;  // MSB first
        if (zi == 0) c.zero_levels[static_cast<std::size_t>(bit)][static_cast<std::size_t>(n0[static_cast<std::size_t>(bit)]++)] = lev;
        else c.one_levels[static_cast<std::size_t>(bit)][static_cast<std::size_t>(n1[static_cast<std::size_t>(bit)]++)] = lev;
      }
    }
    return c;
  }();
  return cache;
}

// Max-log LLR for one PAM axis. The per-bit levels are pre-split into bit=0 / bit=1 halves so
// the inner loop is branch-free FMA + min (auto-vectorizes). Bitwise-identical to a
// code-bit-tested min-search: min only selects values, so regrouping changes no arithmetic.
template <int K>
inline void pam_axis_llr(float r, const AxisConstellation<K>& ax, float inv_nv, float* out /*K*/) {
  constexpr int HALF = AxisConstellation<K>::kHalf;
  for (int bit = 0; bit < K; ++bit) {
    float d0 = 1e30f, d1 = 1e30f;
    for (int c = 0; c < HALF; ++c) {
      const float a = r - ax.zero_levels[static_cast<std::size_t>(bit)][static_cast<std::size_t>(c)];
      const float b = r - ax.one_levels[static_cast<std::size_t>(bit)][static_cast<std::size_t>(c)];
      d0 = std::min(d0, a * a);
      d1 = std::min(d1, b * b);
    }
    out[bit] = (d1 - d0) * inv_nv;
  }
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

template <int K>
static void qam_llr_impl(const cf* in, std::size_t n_sym, float inv_nv, float* llr, BitOrder order) {
  const auto& ax = axis_constellation<K>();
  constexpr int B = 2 * K;
  for (std::size_t s = 0; s < n_sym; ++s) {
    float axis_llr[2][K];
    pam_axis_llr<K>(in[s].real(), ax, inv_nv, axis_llr[0]);
    pam_axis_llr<K>(in[s].imag(), ax, inv_nv, axis_llr[1]);
    for (int j = 0; j < K; ++j) {
      const std::size_t idx_i = (order == BitOrder::kBlockI) ? (s * static_cast<std::size_t>(B) + static_cast<std::size_t>(j))
                                                             : (s * static_cast<std::size_t>(B) + static_cast<std::size_t>(2 * j));
      const std::size_t idx_q = (order == BitOrder::kBlockI)
                                    ? (s * static_cast<std::size_t>(B) + static_cast<std::size_t>(K + j))
                                    : (s * static_cast<std::size_t>(B) + static_cast<std::size_t>(2 * j + 1));
      llr[idx_i] = axis_llr[0][j];
      llr[idx_q] = axis_llr[1][j];
    }
  }
}

void qam_llr(const cf* in, std::size_t n_sym, Qam q, float noise_var, float* llr, BitOrder order) {
  if (noise_var <= 0.f) throw std::runtime_error("qam_llr: noise_var must be > 0");
  const float inv_nv = 1.f / noise_var;
  switch (q) {
    case Qam::kQPSK:   qam_llr_impl<1>(in, n_sym, inv_nv, llr, order); break;
    case Qam::kQAM16:  qam_llr_impl<2>(in, n_sym, inv_nv, llr, order); break;
    case Qam::kQAM64:  qam_llr_impl<3>(in, n_sym, inv_nv, llr, order); break;
    case Qam::kQAM256: qam_llr_impl<4>(in, n_sym, inv_nv, llr, order); break;
  }
}

}  // namespace phy::nr
