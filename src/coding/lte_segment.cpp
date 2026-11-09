// phy/coding/lte_segment.cpp
#include "phy/coding/lte_segment.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "phy/coding/crc.h"
#include "phy/coding/lte_qpp.h"

namespace phy::coding {

namespace {

constexpr int kZ = 6144;  // maximum code block size
constexpr int kL = 24;    // CRC24B length

// 36.212 Table 5.1.4.1-1: sub-block interleaver column permutation (32 columns).
constexpr int kSubBlockPerm[32] = {0,  16, 8,  24, 4,  20, 12, 28, 2,  18, 10, 26, 6,  22, 14, 30,
                                   1,  17, 9,  25, 5,  21, 13, 29, 3,  19, 11, 27, 7,  23, 15, 31};

// Smallest valid K >= v, and largest valid K < v, from the turbo block-size table.
int lte_k_ge(int v) {
  for (int i = 0; i < lte_qpp_count; ++i)
    if (lte_qpp[i][0] >= v) return lte_qpp[i][0];
  throw std::runtime_error("lte_k_ge: no valid K");
}

int lte_k_lt(int v) {
  int best = -1;
  for (int i = 0; i < lte_qpp_count; ++i)
    if (lte_qpp[i][0] < v) best = lte_qpp[i][0];
  if (best < 0) throw std::runtime_error("lte_k_lt: no valid K");
  return best;
}

}  // namespace

LteSegInfo lte_seg_info(int B) {
  if (B <= 0) throw std::runtime_error("lte_seg_info: B must be positive");
  LteSegInfo s;
  s.B = B;

  if (B <= kZ) {
    // no segmentation; the single block is padded up to a valid size
    s.C = 1;
    s.segmented = false;
    s.K_plus = lte_k_ge(B);
    s.K_minus = s.K_plus;
    s.C_plus = 1;
    s.C_minus = 0;
    s.F = s.K_plus - B;
    return s;
  }

  s.segmented = true;
  s.C = (B + (kZ - kL) - 1) / (kZ - kL);
  const int Bp = B + s.C * kL;
  s.K_plus = lte_k_ge((Bp + s.C - 1) / s.C);
  s.K_minus = lte_k_lt(s.K_plus);
  // C_minus = floor((C*K_plus - B') / (K_plus - K_minus))  [TS 36.212 5.1.2]
  s.C_minus = (s.C * s.K_plus - Bp) / (s.K_plus - s.K_minus);
  s.C_plus = s.C - s.C_minus;
  s.F = s.C_plus * s.K_plus + s.C_minus * s.K_minus - Bp;
  return s;
}

void lte_segment(const bvec& blk, std::vector<std::vector<int8_t>>& blocks) {
  const LteSegInfo s = lte_seg_info(static_cast<int>(blk.size()));
  blocks.clear();
  blocks.resize(static_cast<std::size_t>(s.C));

  // distribute the input bits across blocks (K_plus blocks first, then K_minus blocks,
  // with the <NULL> fillers prepended to the first block)
  std::size_t pos = 0;
  int fillerLeft = s.F;
  for (int c = 0; c < s.C; ++c) {
    const int K = (c < s.C_minus) ? s.K_minus : s.K_plus;
    std::vector<int8_t>& out = blocks[static_cast<std::size_t>(c)];
    out.assign(static_cast<std::size_t>(K), 0);

    const int fillers = (c == 0) ? fillerLeft : 0;
    for (int i = 0; i < fillers; ++i) out[static_cast<std::size_t>(i)] = -1;
    // the trailing L bits of every block are the CRC24B (only when segmented)
    const int crcBits = s.segmented ? kL : 0;
    const int dataBits = K - fillers - crcBits;
    for (int i = 0; i < dataBits; ++i) {
      if (pos >= blk.size()) throw std::runtime_error("lte_segment: input too short");
      out[static_cast<std::size_t>(fillers + i)] = static_cast<std::int8_t>(blk[pos++]);
    }
    if (c == 0) fillerLeft = 0;

    if (s.segmented) {
      // CRC24B over the K-L payload bits, with <NULL> fillers treated as 0
      bvec cov(static_cast<std::size_t>(K - kL));
      for (int i = 0; i < K - kL; ++i) cov[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(out[static_cast<std::size_t>(i)] == 1 ? 1 : 0);
      crc_append(cov, CrcType::CRC24B);
      for (int i = 0; i < kL; ++i)
        out[static_cast<std::size_t>(K - kL + i)] = static_cast<std::int8_t>(cov[static_cast<std::size_t>(cov.size() - kL + i)]);
    }
  }
  if (pos != blk.size()) throw std::runtime_error("lte_segment: input not fully consumed");
}

bool lte_desegment(const std::vector<std::vector<int8_t>>& blocks, bvec& blk) {
  if (blocks.empty()) return false;
  const bool segmented = blocks.size() > 1;
  blk.clear();
  blk.reserve(blocks.size() * 6200);

  for (const auto& b : blocks) {
    const int K = static_cast<int>(b.size());
    int limit = K;
    if (segmented) {
      // verify CRC24B over the payload, fillers treated as 0
      bvec cov(static_cast<std::size_t>(K));
      for (int i = 0; i < K; ++i) cov[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(b[static_cast<std::size_t>(i)] == 1 ? 1 : 0);
      if (!crc_check(cov, CrcType::CRC24B)) return false;
      limit = K - kL;  // strip the CRC
    }
    for (int i = 0; i < limit; ++i)
      if (b[static_cast<std::size_t>(i)] >= 0) blk.push_back(static_cast<std::uint8_t>(b[static_cast<std::size_t>(i)]));
  }
  return true;
}

void lte_rate_match_turbo(const std::vector<int8_t>& d3, int E, int rv, bvec& out) {
  const int len = static_cast<int>(d3.size());
  if (len % 3 != 0) throw std::runtime_error("lte_rate_match_turbo: input length must be a multiple of 3");
  const int Kp = len / 3;  // K' = K + 4 (including tail bits)
  if (rv < 0 || rv > 3) throw std::runtime_error("lte_rate_match_turbo: rv must be 0..3");

  const int Csub = 32;
  const int Rsub = (Kp + Csub - 1) / Csub;
  const int Kpi = Rsub * Csub;  // K_Pi, the padded sub-block length

  // 36.212 5.1.4.1.1 sub-block interleaving.
  // The <NULL> dummy bits are PREPENDED (y_k = <NULL> for k < N_D, y_{N_D+k} = d_k), and
  // v_k = y[(k mod R_sub)*C_sub + Pi(k div R_sub)]. Sub-blocks 0 and 1 share the same
  // index; sub-block 2 uses index+1 (cyclically). Both details were recovered from an
  // exhaustive binary-signature probe of the MATLAB matcher (see tools/probe_lte_rm_binary.m)
  // -- intuiting them from the spec text alone had produced a wrong bit layout.
  const int ND = Kpi - Kp;  // number of prepended dummy bits
  std::vector<int8_t> v[3];
  for (int i = 0; i < 3; ++i) {
    v[i].assign(static_cast<std::size_t>(Kpi), -1);
    for (int k = 0; k < Kpi; ++k) {
      const int row = k % Rsub;
      const int col = k / Rsub;
      int yIdx = row * Csub + kSubBlockPerm[col];
      if (i == 2) {
        yIdx += 1;
        if (yIdx >= Kpi) yIdx -= Kpi;  // cyclic shift for the second parity stream
      }
      const int dIdx = yIdx - ND;  // map back into d
      if (dIdx >= 0 && dIdx < Kp) v[i][static_cast<std::size_t>(k)] = d3[static_cast<std::size_t>(i * Kp + dIdx)];
    }
  }

  // 36.212 5.1.4.1.2 bit collection: w_k = v^(0)_k; w_{Kpi+2k} = v^(1)_k, w_{Kpi+2k+1} = v^(2)_k
  std::vector<int8_t> w(static_cast<std::size_t>(3 * Kpi), -1);
  for (int k = 0; k < Kpi; ++k) w[static_cast<std::size_t>(k)] = v[0][static_cast<std::size_t>(k)];
  for (int k = 0; k < Kpi; ++k) {
    w[static_cast<std::size_t>(Kpi + 2 * k)] = v[1][static_cast<std::size_t>(k)];
    w[static_cast<std::size_t>(Kpi + 2 * k + 1)] = v[2][static_cast<std::size_t>(k)];
  }

  // 36.212 5.1.4.1.2 bit selection. k0 is defined on the UNCOMPRESSED circular buffer of
  // length K_w = 3*K_Pi; the <NULL> entries are then simply skipped as the buffer is read
  // (compressing it). Computing k0 directly on the compressed length gives the wrong start
  // whenever padding exists.
  const int Kw = 3 * Kpi;
  int k0 = Rsub * (2 * ((Kw + 8 * Rsub - 1) / (8 * Rsub)) * rv + 2);
  k0 %= Kw;
  out.resize(static_cast<std::size_t>(E));
  int pos = k0;
  int emitted = 0;
  long long guard = 0;
  const long long kGuardLimit = static_cast<long long>(E) + 8LL * Kw;
  while (emitted < E) {
    const int8_t bit = w[static_cast<std::size_t>(pos)];
    if (bit >= 0) out[static_cast<std::size_t>(emitted++)] = static_cast<std::uint8_t>(bit);
    pos = (pos + 1) % Kw;
    if (++guard > kGuardLimit && emitted < E) throw std::runtime_error("lte_rate_match_turbo: no transmittable bits");
  }
}

// Build the list of transmittable buffer entries as (stream, index-within-stream), in
// circular-buffer order, plus the compressed offset of the uncompressed k0.
namespace {

struct TurboBuffer {
  std::vector<std::pair<int, int>> entries;  // (stream, d index)
  int k0c = 0;                               // compressed start offset
  int kw = 0;                                // uncompressed buffer length
};

TurboBuffer build_turbo_buffer(int Kp, int rv) {
  constexpr int Csub = 32;
  constexpr int kPerm[32] = {0, 16, 8, 24, 4, 20, 12, 28, 2, 18, 10, 26, 6, 22, 14, 30,
                             1, 17, 9, 25, 5, 21, 13, 29, 3, 19, 11, 27, 7, 23, 15, 31};
  const int Rsub = (Kp + Csub - 1) / Csub;
  const int Kpi = Rsub * Csub;
  const int ND = Kpi - Kp;
  const int Kw = 3 * Kpi;

  TurboBuffer t;
  t.kw = Kw;
  t.entries.reserve(static_cast<std::size_t>(Kw));

  // uncompressed validity, to convert k0 into the compressed index
  std::vector<char> valid(static_cast<std::size_t>(Kw), 0);
  for (int k = 0; k < Kpi; ++k) {
    const int row = k % Rsub, col = k / Rsub;
    const int y0 = row * Csub + kPerm[col];
    if (y0 - ND >= 0 && y0 - ND < Kp) valid[static_cast<std::size_t>(k)] = 1;
    if (y0 - ND >= 0 && y0 - ND < Kp) t.entries.emplace_back(0, y0 - ND);
  }
  for (int k = 0; k < Kpi; ++k) {
    const int row = k % Rsub, col = k / Rsub;
    const int y0 = row * Csub + kPerm[col];
    const int d1 = y0 - ND;
    if (d1 >= 0 && d1 < Kp) {
      valid[static_cast<std::size_t>(Kpi + 2 * k)] = 1;
      t.entries.emplace_back(1, d1);
    }
    int y2 = y0 + 1;
    if (y2 >= Kpi) y2 -= Kpi;
    const int d2 = y2 - ND;
    if (d2 >= 0 && d2 < Kp) {
      valid[static_cast<std::size_t>(Kpi + 2 * k + 1)] = 1;
      t.entries.emplace_back(2, d2);
    }
  }

  int k0 = Rsub * (2 * ((Kw + 8 * Rsub - 1) / (8 * Rsub)) * rv + 2);
  k0 %= Kw;
  int cnt = 0;
  for (int i = 0; i < k0; ++i) cnt += valid[static_cast<std::size_t>(i)];
  t.k0c = cnt;
  return t;
}

}  // namespace

void lte_rate_recover_turbo(const float* llr, int E, int Kp, int rv, std::vector<float>& d3llr) {
  const TurboBuffer t = build_turbo_buffer(Kp, rv);
  d3llr.assign(static_cast<std::size_t>(3 * Kp), 0.f);
  const int Ncb = static_cast<int>(t.entries.size());
  if (Ncb == 0) throw std::runtime_error("lte_rate_recover_turbo: empty buffer");
  for (int j = 0; j < E; ++j) {
    const int idx = (t.k0c + j) % Ncb;
    const auto& pr = t.entries[static_cast<std::size_t>(idx)];
    d3llr[static_cast<std::size_t>(pr.first * Kp + pr.second)] += llr[j];
  }
}

void lte_rate_recover_conv(const float* llr, int E, int Kp, std::vector<float>& d3llr) {
  constexpr int Csub = 32;
  constexpr int kPerm[32] = {0, 16, 8, 24, 4, 20, 12, 28, 2, 18, 10, 26, 6, 22, 14, 30,
                             1, 17, 9, 25, 5, 21, 13, 29, 3, 19, 11, 27, 7, 23, 15, 31};
  const int Rsub = (Kp + Csub - 1) / Csub;
  const int Kpi = Rsub * Csub;
  const int ND = Kpi - Kp;
  const int Kw = 3 * Kpi;

  // sequential collection: stream i occupies [i*Kpi, (i+1)*Kpi)
  std::vector<std::pair<int, int>> entries;
  entries.reserve(static_cast<std::size_t>(Kw));
  for (int i = 0; i < 3; ++i) {
    for (int k = 0; k < Kpi; ++k) {
      const int row = k % Rsub, col = k / Rsub;
      const int y = (row * Csub + kPerm[col]) ^ 1;
      const int d = y - ND;
      if (d >= 0 && d < Kp) entries.emplace_back(i, d);
    }
  }
  d3llr.assign(static_cast<std::size_t>(3 * Kp), 0.f);
  const int Ncb = static_cast<int>(entries.size());
  if (Ncb == 0) throw std::runtime_error("lte_rate_recover_conv: empty buffer");
  for (int j = 0; j < E; ++j) {
    const auto& pr = entries[static_cast<std::size_t>(j % Ncb)];
    d3llr[static_cast<std::size_t>(pr.first * Kp + pr.second)] += llr[j];
  }
}

void lte_rate_match_conv(const std::vector<int8_t>& d3, int E, bvec& out) {
  // 36.212 5.1.4.2: same sub-block interleaving / collection as turbo but with no
  // redundancy version (k0 = 0) and no sub-block-2 index shift.
  const int len = static_cast<int>(d3.size());
  if (len % 3 != 0) throw std::runtime_error("lte_rate_match_conv: input length must be a multiple of 3");
  const int Kp = len / 3;
  const int Csub = 32;
  const int Rsub = (Kp + Csub - 1) / Csub;
  const int Kpi = Rsub * Csub;
  const int ND = Kpi - Kp;

  std::vector<int8_t> v[3];
  for (int i = 0; i < 3; ++i) {
    v[i].assign(static_cast<std::size_t>(Kpi), -1);
    for (int k = 0; k < Kpi; ++k) {
      // Convolutional sub-block interleaving: identical structure to turbo but the source
      // column index is the permutation value with its LSB FLIPPED (P[j] XOR 1), recovered
      // from a 12-bit binary-signature probe. That is not the same as adding or subtracting
      // one (the two agree only for even P[j]).
      const int row = k % Rsub;
      const int col = k / Rsub;
      const int yIdx = (row * Csub + kSubBlockPerm[col]) ^ 1;
      const int dIdx = yIdx - ND;
      if (dIdx >= 0 && dIdx < Kp) v[i][static_cast<std::size_t>(k)] = d3[static_cast<std::size_t>(i * Kp + dIdx)];
    }
  }

  std::vector<int8_t> w(static_cast<std::size_t>(3 * Kpi), -1);
  // 36.212 5.1.4.2.2: convolutional bit collection is SEQUENTIAL (v0, then v1, then v2),
  // unlike the turbo case where the two parity streams are interleaved pairwise.
  for (int i = 0; i < 3; ++i)
    for (int k = 0; k < Kpi; ++k) w[static_cast<std::size_t>(i * Kpi + k)] = v[i][static_cast<std::size_t>(k)];

  const int Kw = 3 * Kpi;
  out.resize(static_cast<std::size_t>(E));
  int pos = 0;
  int emitted = 0;
  long long guard = 0;
  const long long kGuardLimit = static_cast<long long>(E) + 8LL * Kw;
  while (emitted < E) {
    const int8_t bit = w[static_cast<std::size_t>(pos)];
    if (bit >= 0) out[static_cast<std::size_t>(emitted++)] = static_cast<std::uint8_t>(bit);
    pos = (pos + 1) % Kw;
    if (++guard > kGuardLimit && emitted < E) throw std::runtime_error("lte_rate_match_conv: no transmittable bits");
  }
}

}  // namespace phy::coding
