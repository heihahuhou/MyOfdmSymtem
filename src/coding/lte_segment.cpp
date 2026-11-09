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

  // 36.212 5.1.4.1.1 sub-block interleaving: v^(i)_k = y_{Pi(k)} with the R_sub x C_sub
  // matrix written row-major, i.e. v[k] = d[(k % R_sub)*C_sub + Pi(k / R_sub)].
  std::vector<int8_t> v[3];
  for (int i = 0; i < 3; ++i) {
    v[i].assign(static_cast<std::size_t>(Kpi), -1);
    for (int k = 0; k < Kpi; ++k) {
      const int row = k % Rsub;
      const int col = k / Rsub;
      const int src = row * Csub + kSubBlockPerm[col];
      if (src < Kp) v[i][static_cast<std::size_t>(k)] = d3[static_cast<std::size_t>(i * Kp + src)];
    }
  }

  // 36.212 5.1.4.1.2 bit collection: w_k = v^(0)_k; w_{Kpi+2k} = v^(1)_k, w_{Kpi+2k+1} = v^(2)_k
  std::vector<int8_t> w(static_cast<std::size_t>(3 * Kpi), -1);
  for (int k = 0; k < Kpi; ++k) w[static_cast<std::size_t>(k)] = v[0][static_cast<std::size_t>(k)];
  for (int k = 0; k < Kpi; ++k) {
    w[static_cast<std::size_t>(Kpi + 2 * k)] = v[1][static_cast<std::size_t>(k)];
    w[static_cast<std::size_t>(Kpi + 2 * k + 1)] = v[2][static_cast<std::size_t>(k)];
  }

  // NULL removal -> circular buffer of length N_cb
  std::vector<int8_t> buf;
  buf.reserve(w.size());
  for (std::int8_t x : w)
    if (x >= 0) buf.push_back(x);
  if (buf.empty()) throw std::runtime_error("lte_rate_match_turbo: empty buffer");
  const int Ncb = static_cast<int>(buf.size());

  // 36.212 5.1.4.1.2 bit selection: k0 = R_sub*(2*ceil(N_cb/(8*R_sub))*rv + 2)
  const int k0 = Rsub * (2 * ((Ncb + 8 * Rsub - 1) / (8 * Rsub)) * rv + 2);
  out.resize(static_cast<std::size_t>(E));
  for (int j = 0; j < E; ++j) out[static_cast<std::size_t>(j)] = static_cast<std::uint8_t>(buf[static_cast<std::size_t>((k0 + j) % Ncb)]);
}

void lte_rate_match_conv(const std::vector<int8_t>& d3, int E, bvec& out) {
  const int len = static_cast<int>(d3.size());
  if (len % 3 != 0) throw std::runtime_error("lte_rate_match_conv: input length must be a multiple of 3");
  const int Kpi = len / 3;
  const int Csub = 32;
  const int Rsub = (Kpi + Csub - 1) / Csub;
  const int Kw = Rsub * Csub;

  std::vector<int8_t> w(static_cast<std::size_t>(3 * Kw), -1);
  for (int stream = 0; stream < 3; ++stream)
    for (int k = 0; k < Kpi; ++k) {
      const int row = k % Rsub;
      const int col = k / Rsub;
      const int srcCol = kSubBlockPerm[col];
      const int srcIdx = row + srcCol * Rsub;
      w[static_cast<std::size_t>(stream * Kpi + k)] = (srcIdx < Kpi) ? d3[static_cast<std::size_t>(srcIdx)] : -1;
    }

  std::vector<int8_t> buf;
  buf.reserve(static_cast<std::size_t>(3 * Kw));
  for (int i = 0; i < 3 * Kw; ++i) {
    const int idx = (i % 3) * Kpi + (i / 3);
    if (idx < static_cast<int>(w.size()) && w[static_cast<std::size_t>(idx)] >= 0) buf.push_back(w[static_cast<std::size_t>(idx)]);
  }
  if (buf.empty()) throw std::runtime_error("lte_rate_match_conv: empty buffer");
  const int Ncb = static_cast<int>(buf.size());
  out.resize(static_cast<std::size_t>(E));
  for (int j = 0; j < E; ++j) out[static_cast<std::size_t>(j)] = static_cast<std::uint8_t>(buf[static_cast<std::size_t>(j % Ncb)]);
}

}  // namespace phy::coding
