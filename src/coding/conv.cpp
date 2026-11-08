// phy/coding/conv.cpp
#include "phy/coding/conv.h"

#include <array>
#include <algorithm>
#include <stdexcept>

namespace phy::coding {

namespace {

// octal generator polynomials, bit i (LSB) = coefficient of D^i
constexpr std::uint8_t kG[3] = {0133, 0171, 0165};  // 0x5B, 0x79, 0x75

inline std::uint8_t parity(std::uint8_t g, std::uint8_t d, std::uint8_t m1, std::uint8_t m2, std::uint8_t m3,
                           std::uint8_t m4, std::uint8_t m5, std::uint8_t m6) {
  // octal generator, MSB = D^0 (input), LSB = D^6 (last delay)
  std::uint8_t p = 0;
  if (g & 0x40) p ^= d;
  if (g & 0x20) p ^= m1;
  if (g & 0x10) p ^= m2;
  if (g & 0x08) p ^= m3;
  if (g & 0x04) p ^= m4;
  if (g & 0x02) p ^= m5;
  if (g & 0x01) p ^= m6;
  return p & 1u;
}

// trellis: 64 states (state = m1 | m2<<1 | ... | m6<<5)
struct ConvTrellis {
  int next[64][2];
  std::uint8_t out[64][2][3];
  ConvTrellis() {
    for (int s = 0; s < 64; ++s) {
      const int m1 = s & 1, m2 = (s >> 1) & 1, m3 = (s >> 2) & 1, m4 = (s >> 3) & 1, m5 = (s >> 4) & 1,
                m6 = (s >> 5) & 1;
      for (int d = 0; d < 2; ++d) {
        const int ns = d | (m1 << 1) | (m2 << 2) | (m3 << 3) | (m4 << 4) | (m5 << 5);
        next[s][d] = ns;
        for (int j = 0; j < 3; ++j)
          out[s][d][j] = parity(kG[j], static_cast<std::uint8_t>(d), static_cast<std::uint8_t>(m1),
                                static_cast<std::uint8_t>(m2), static_cast<std::uint8_t>(m3),
                                static_cast<std::uint8_t>(m4), static_cast<std::uint8_t>(m5),
                                static_cast<std::uint8_t>(m6));
      }
    }
  }
};

const ConvTrellis& ctrellis() {
  static const ConvTrellis t;
  return t;
}

}  // namespace

void conv_encode(const std::uint8_t* d, int K, bvec& out) {
  if (K < 6) throw std::runtime_error("conv_encode: K must be >= 6");
  // tail-biting: initialize registers with the last 6 input bits
  std::uint8_t m1 = d[K - 1], m2 = d[K - 2], m3 = d[K - 3], m4 = d[K - 4], m5 = d[K - 5], m6 = d[K - 6];

  out.assign(static_cast<std::size_t>(3 * K), 0);
  for (int k = 0; k < K; ++k) {
    const std::uint8_t dd = d[k];
    out[static_cast<std::size_t>(k)] = parity(kG[0], dd, m1, m2, m3, m4, m5, m6);
    out[static_cast<std::size_t>(K + k)] = parity(kG[1], dd, m1, m2, m3, m4, m5, m6);
    out[static_cast<std::size_t>(2 * K + k)] = parity(kG[2], dd, m1, m2, m3, m4, m5, m6);
    m6 = m5;
    m5 = m4;
    m4 = m3;
    m3 = m2;
    m2 = m1;
    m1 = dd;
  }
}

void conv_decode(const float* llr_in, int K, bvec& out) {
  if (K < 6) throw std::runtime_error("conv_decode: K must be >= 6");
  const ConvTrellis& tr = ctrellis();
  constexpr int NS = 64;

  std::array<float, NS> pm;
  pm.fill(0.0f);  // uniform initial state (tail-biting approximation)

  std::vector<std::array<int, NS>> prev(static_cast<std::size_t>(K));  // survivor state per step

  std::array<float, NS> npm;
  for (int k = 0; k < K; ++k) {
    npm.fill(-1e30f);
    auto& p = prev[static_cast<std::size_t>(k)];
    p.fill(0);
    for (int s = 0; s < NS; ++s) {
      for (int d = 0; d < 2; ++d) {
        float bm = 0.0f;
        for (int j = 0; j < 3; ++j) {
          const float l = llr_in[static_cast<std::size_t>(j * K + k)];
          bm += (tr.out[s][d][j] == 0) ? l : -l;
        }
        const int ns = tr.next[s][d];
        const float cand = pm[static_cast<std::size_t>(s)] + bm;
        if (cand > npm[static_cast<std::size_t>(ns)]) {
          npm[static_cast<std::size_t>(ns)] = cand;
          p[static_cast<std::size_t>(ns)] = s;
        }
      }
    }
    pm = npm;
  }

  // best final state
  int best = 0;
  for (int s = 1; s < NS; ++s)
    if (pm[static_cast<std::size_t>(s)] > pm[static_cast<std::size_t>(best)]) best = s;

  // traceback (state -> previous state, bit = LSB of state)
  out.resize(static_cast<std::size_t>(K));
  int state = best;
  for (int k = K - 1; k >= 0; --k) {
    out[static_cast<std::size_t>(k)] = static_cast<std::uint8_t>(state & 1);
    state = prev[static_cast<std::size_t>(k)][static_cast<std::size_t>(state)];
  }
}

}  // namespace phy::coding
