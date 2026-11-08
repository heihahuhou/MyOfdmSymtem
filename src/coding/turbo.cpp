// phy/coding/turbo.cpp
#include "phy/coding/turbo.h"

#include <array>
#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "phy/coding/lte_qpp.h"

namespace phy::coding {

namespace {

// RSC constituent encoder state: s0 = most recent (LSB), s1, s2 (MSB).
struct RscEncoder {
  std::uint8_t s0 = 0, s1 = 0, s2 = 0;
  std::uint8_t step(std::uint8_t d) {
    const std::uint8_t fb = d ^ s1 ^ s2;
    const std::uint8_t z = fb ^ s0 ^ s2;
    s2 = s1;
    s1 = s0;
    s0 = fb;
    return z;
  }
  // termination step: input = feedback f = s1^s2, register input = 0, returns {systematic, parity}
  std::pair<std::uint8_t, std::uint8_t> term() {
    const std::uint8_t f = s1 ^ s2;
    const std::uint8_t z = s0 ^ s2;  // fb == 0 during termination
    s2 = s1;
    s1 = s0;
    s0 = 0;
    return {f, z};
  }
};

struct Trellis {
  int next[8][2];
  std::uint8_t par[8][2];
  Trellis() {
    for (int s = 0; s < 8; ++s) {
      const int s0 = s & 1, s1 = (s >> 1) & 1, s2 = (s >> 2) & 1;
      for (int d = 0; d < 2; ++d) {
        const int fb = d ^ s1 ^ s2;
        const int z = fb ^ s0 ^ s2;
        next[s][d] = fb | (s0 << 1) | (s1 << 2);
        par[s][d] = static_cast<std::uint8_t>(z);
      }
    }
  }
};

const Trellis& trellis() {
  static const Trellis t;
  return t;
}

// one constituent max-log-MAP decode pass. a = a-priori LLR (length K), sys/p1 = channel
// LLRs. Returns extrinsic LLR (length K) in `ext`.
void map_decode(const float* sys, const float* p, const float* a, int K, float* ext) {
  const Trellis& tr = trellis();
  const float kNeg = -1e30f;

  // dynamic storage
  std::vector<std::array<float, 8>> alpha_v(static_cast<std::size_t>(K) + 1);
  std::array<float, 8> beta;

  // forward
  auto& A = alpha_v;
  A[0].fill(kNeg);
  A[0][0] = 0.0f;
  for (int k = 0; k < K; ++k) {
    A[k + 1].fill(kNeg);
    for (int s = 0; s < 8; ++s) {
      if (A[k][s] <= kNeg / 2) continue;
      for (int d = 0; d < 2; ++d) {
        const float g = ((d == 0) ? 0.5f : -0.5f) * (sys[k] + a[k]) +
                        ((tr.par[s][d] == 0) ? 0.5f : -0.5f) * p[k];
        const int ns = tr.next[s][d];
        A[k + 1][ns] = std::max(A[k + 1][ns], A[k][s] + g);
      }
    }
  }

  // backward + extrinsic. Uniform final-state prior: the K data bits end in an unknown
  // state (the 3 tail bits -- not processed here -- drive it to 0), so all beta[K] = 0.
  beta.fill(0.0f);
  for (int k = K - 1; k >= 0; --k) {
    std::array<float, 8> beta_new;
    beta_new.fill(kNeg);
    float m0 = kNeg, m1 = kNeg;
    for (int s = 0; s < 8; ++s) {
      for (int d = 0; d < 2; ++d) {
        const int ns = tr.next[s][d];
        if (beta[ns] <= kNeg / 2) continue;
        const float g = ((d == 0) ? 0.5f : -0.5f) * (sys[k] + a[k]) +
                        ((tr.par[s][d] == 0) ? 0.5f : -0.5f) * p[k];
        const float metric = A[k][s] + g + beta[ns];
        if (d == 0) m0 = std::max(m0, metric);
        else m1 = std::max(m1, metric);
        beta_new[s] = std::max(beta_new[s], g + beta[ns]);
      }
    }
    beta = beta_new;
    // APP LLR = m0 - m1; extrinsic = APP - (sys + a)
    ext[k] = (m0 - m1) - (sys[k] + a[k]);
  }
}

}  // namespace

void turbo_encode(const std::uint8_t* d, int K, bvec& out) {
  int f1, f2;
  lte_qpp_lookup(K, f1, f2);
  if (f1 < 0) throw std::runtime_error("turbo_encode: illegal block size K=" + std::to_string(K));

  const int D = K + 4;
  out.assign(static_cast<std::size_t>(3 * D), 0);

  RscEncoder e1, e2;
  for (int k = 0; k < K; ++k) {
    const std::uint8_t dk = d[k];
    out[k] = dk;
    out[D + k] = e1.step(dk);
    const int pi = static_cast<int>((static_cast<long long>(f1) * k + static_cast<long long>(f2) * k * k) % K);
    out[2 * D + k] = e2.step(d[pi]);
  }

  std::uint8_t x1[3], z1[3], x2[3], z2[3];
  for (int t = 0; t < 3; ++t) {
    auto [x, z] = e1.term();
    x1[t] = x;
    z1[t] = z;
  }
  for (int t = 0; t < 3; ++t) {
    auto [x, z] = e2.term();
    x2[t] = x;
    z2[t] = z;
  }

  // tail interleaving (determined empirically against lteTurboEncode)
  out[K + 0] = x1[0];
  out[K + 1] = z1[1];
  out[K + 2] = x2[0];
  out[K + 3] = z2[1];
  out[D + K + 0] = z1[0];
  out[D + K + 1] = x1[2];
  out[D + K + 2] = z2[0];
  out[D + K + 3] = x2[2];
  out[2 * D + K + 0] = x1[1];
  out[2 * D + K + 1] = z1[2];
  out[2 * D + K + 2] = x2[1];
  out[2 * D + K + 3] = z2[2];
}

void turbo_decode(const float* llr_sys, const float* llr_p1, const float* llr_p2, int K, int iterations, fvec& llr_out) {
  int f1, f2;
  lte_qpp_lookup(K, f1, f2);
  if (f1 < 0) throw std::runtime_error("turbo_decode: illegal block size K=" + std::to_string(K));

  // interleaver / deinterleaver
  std::vector<int> pi(static_cast<std::size_t>(K)), dpi(static_cast<std::size_t>(K));
  for (int i = 0; i < K; ++i) {
    pi[i] = static_cast<int>((static_cast<long long>(f1) * i + static_cast<long long>(f2) * i * i) % K);
    dpi[pi[i]] = i;
  }

  // interleaved systematic for decoder 2. P2 is already in interleaved order (encoder 2
  // encodes the interleaved input), so it is passed through directly, not re-interleaved.
  fvec sys_int(static_cast<std::size_t>(K));
  for (int i = 0; i < K; ++i) sys_int[static_cast<std::size_t>(i)] = llr_sys[static_cast<std::size_t>(pi[static_cast<std::size_t>(i)])];

  fvec La1(static_cast<std::size_t>(K), 0.0f), Le1(static_cast<std::size_t>(K));
  fvec La2(static_cast<std::size_t>(K), 0.0f), Le2(static_cast<std::size_t>(K));

  for (int it = 0; it < iterations; ++it) {
    map_decode(llr_sys, llr_p1, La1.data(), K, Le1.data());
    for (int i = 0; i < K; ++i) La2[static_cast<std::size_t>(i)] = Le1[static_cast<std::size_t>(pi[static_cast<std::size_t>(i)])];
    map_decode(sys_int.data(), llr_p2, La2.data(), K, Le2.data());
    for (int i = 0; i < K; ++i) La1[static_cast<std::size_t>(i)] = Le2[static_cast<std::size_t>(dpi[static_cast<std::size_t>(i)])];
  }

  llr_out.resize(static_cast<std::size_t>(K));
  for (int i = 0; i < K; ++i) llr_out[i] = llr_sys[i] + Le1[i] + La1[i];
}

void turbo_decode_bits(const float* llr_sys, const float* llr_p1, const float* llr_p2, int K, int iterations, bvec& out) {
  fvec llr;
  turbo_decode(llr_sys, llr_p1, llr_p2, K, iterations, llr);
  out.resize(static_cast<std::size_t>(K));
  for (int i = 0; i < K; ++i) out[i] = llr[i] > 0.f ? 0u : 1u;
}

}  // namespace phy::coding
