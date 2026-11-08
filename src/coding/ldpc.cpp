// phy/coding/ldpc.cpp
// NR LDPC encoding, ported from the 5G Toolbox internal encode.m so it is bit-exact with
// TS 38.212 5.3.2. The lifted base graph uses the convention: a shift value p at block
// (i,j) means C[:,i] += rot_left(B[:,j], p), where rot_left(v,p)[r] = v[(r+p) mod Zc].
#include "phy/coding/ldpc.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "phy/coding/nr_tables.h"

namespace phy::coding {

namespace {

using BV = std::vector<std::uint8_t>;

// rot_left(v, s)[i] = v[(i + s) % n]   (MATLAB v([(s+1):end 1:s]))
void rot_left(const BV& v, int s, BV& out) {
  const int n = static_cast<int>(v.size());
  out.resize(static_cast<std::size_t>(n));
  const int ss = ((s % n) + n) % n;
  for (int i = 0; i < n; ++i) out[static_cast<std::size_t>(i)] = v[static_cast<std::size_t>((i + ss) % n)];
}

// rot_right(v, s)[i] = v[(i + n - s) % n]   (MATLAB v([(end-s+1):end 1:(end-s)]))
void rot_right(const BV& v, int s, BV& out) {
  const int n = static_cast<int>(v.size());
  out.resize(static_cast<std::size_t>(n));
  const int ss = ((s % n) + n) % n;
  for (int i = 0; i < n; ++i) out[static_cast<std::size_t>(i)] = v[static_cast<std::size_t>((i + n - ss) % n)];
}

void xor_into(BV& acc, const BV& v) {
  for (std::size_t i = 0; i < acc.size(); ++i) acc[i] ^= v[i];
}

// C = A * B over lifted GF(2). A is (rows_A x cols_A) shift values (-1 = zero block).
// B is (cols_A x Zc): B[j] is a Zc-length column vector. C is (rows_A x Zc).
void block_multiply(const std::int16_t* A, int rows_A, int cols_A, int Zc,
                    const std::vector<BV>& B, std::vector<BV>& C) {
  C.assign(static_cast<std::size_t>(rows_A), BV(static_cast<std::size_t>(Zc), 0));
  BV tmp;
  for (int i = 0; i < rows_A; ++i) {
    for (int j = 0; j < cols_A; ++j) {
      const std::int16_t p = A[static_cast<std::size_t>(i) * cols_A + j];
      if (p != -1) {
        rot_left(B[static_cast<std::size_t>(j)], p, tmp);
        xor_into(C[static_cast<std::size_t>(i)], tmp);
      }
    }
  }
}

const std::int16_t* base_matrix(int bgn, int set_idx) {
  using namespace nr_tables;
  if (bgn == 1) return ldpc_bg1[static_cast<std::size_t>(set_idx)][0].data();
  return ldpc_bg2[static_cast<std::size_t>(set_idx)][0].data();
}

}  // namespace

int ldpc_set_index(int Zc) {
  // The 8 lifting-size sets (38.212). Return 0-based index.
  static const int sets[8][8] = {{2, 4, 8, 16, 32, 64, 128, 256},
                                 {3, 6, 12, 24, 48, 96, 192, 384},
                                 {5, 10, 20, 40, 80, 160, 320, -1},
                                 {7, 14, 28, 56, 112, 224, -1, -1},
                                 {9, 18, 36, 72, 144, 288, -1, -1},
                                 {11, 22, 44, 88, 176, 352, -1, -1},
                                 {13, 26, 52, 104, 208, -1, -1, -1},
                                 {15, 30, 60, 120, 240, -1, -1, -1}};
  for (int s = 0; s < 8; ++s)
    for (int j = 0; j < 8 && sets[s][j] != -1; ++j)
      if (Zc == sets[s][j]) return s;
  throw std::runtime_error("ldpc_set_index: invalid lifting size Zc=" + std::to_string(Zc));
}

LdpcParams ldpc_params(int bgn, int K) {
  LdpcParams p;
  p.bgn = bgn;
  p.K_b = (bgn == 1) ? 22 : 10;
  p.N_b = (bgn == 1) ? 68 : 52;
  p.M_b = (bgn == 1) ? 46 : 42;
  if (K % p.K_b != 0) throw std::runtime_error("ldpc_params: K must be a multiple of K_b");
  p.Zc = K / p.K_b;
  p.K = K;
  p.N = p.N_b * p.Zc;
  return p;
}

void ldpc_encode(const std::uint8_t* info, int K, int bgn, bvec& codeword) {
  const LdpcParams prm = ldpc_params(bgn, K);
  const int Zc = prm.Zc, K_b = prm.K_b, N_b = prm.N_b, M_b = prm.M_b;

  // full base graph matrix for this Zc's set, then apply shift = V(i,j) mod Zc
  const int set_idx = ldpc_set_index(Zc);
  const std::int16_t* V = base_matrix(bgn, set_idx);
  const std::size_t Vcols = static_cast<std::size_t>(N_b);

  // P1: rows x K_b (systematic part); shifts reduced mod Zc
  std::vector<std::int16_t> P1(static_cast<std::size_t>(M_b) * K_b);
  for (int i = 0; i < M_b; ++i)
    for (int j = 0; j < K_b; ++j) {
      const std::int16_t v = V[static_cast<std::size_t>(i) * Vcols + j];
      P1[static_cast<std::size_t>(i) * K_b + j] = (v == -1) ? -1 : static_cast<std::int16_t>(v % Zc);
    }

  // reshape info into Zc x K_b (column-major: infoVec[j][r] = info[j*Zc + r])
  std::vector<BV> infoVec(static_cast<std::size_t>(K_b), BV(static_cast<std::size_t>(Zc)));
  for (int j = 0; j < K_b; ++j)
    for (int r = 0; r < Zc; ++r)
      infoVec[static_cast<std::size_t>(j)][static_cast<std::size_t>(r)] =
          info[static_cast<std::size_t>(j) * Zc + r];

  // d = P1 * info : Zc x M_b
  std::vector<BV> d;
  block_multiply(P1.data(), M_b, K_b, Zc, infoVec, d);

  // core parity solve
  const int set1 = set_idx + 1;  // 1-based
  int htype;
  if (bgn == 1) htype = (set1 == 7) ? 2 : 3;
  else htype = (set1 == 4 || set1 == 8) ? 1 : 4;

  BV m1(Zc, 0), m2(Zc, 0), m3(Zc, 0), m4(Zc, 0);
  BV s(Zc, 0), t(Zc, 0);  // scratch
  // s = d0_1 + d0_2 + d0_3 + d0_4
  s = d[0];
  for (int c = 1; c < 4; ++c) xor_into(s, d[static_cast<std::size_t>(c)]);

  switch (htype) {
    case 1: {
      // H1 = [1 0 -1 -1; -1 0 0 -1; 0 -1 0 0; 1 -1 -1 0]
      m1 = s;
      rot_left(m1, 1, t);
      for (int r = 0; r < Zc; ++r) m2[static_cast<std::size_t>(r)] = d[0][static_cast<std::size_t>(r)] ^ t[static_cast<std::size_t>(r)];
      m3 = d[1];
      xor_into(m3, m2);
      m4 = d[2];
      xor_into(m4, m1);
      xor_into(m4, m3);
      break;
    }
    case 2: {
      // H2 = [0 0 -1 -1; 105 0 0 -1; -1 -1 0 0; 0 -1 -1 0]
      m1 = s;
      const int shift = 105 % Zc;
      if (shift > 0) {
        rot_right(m1, shift, t);
        m1 = t;
      }
      m2 = d[0];
      xor_into(m2, m1);
      m4 = d[3];
      xor_into(m4, m1);
      m3 = d[2];
      xor_into(m3, m4);
      break;
    }
    case 3: {
      // H3 = [1 0 -1 -1; 0 0 0 -1; -1 -1 0 0; 1 -1 -1 0]
      m1 = s;
      rot_left(m1, 1, t);
      m2 = d[0];
      xor_into(m2, t);
      m3 = d[1];
      xor_into(m3, m1);
      xor_into(m3, m2);
      m4 = d[2];
      xor_into(m4, m3);
      break;
    }
    default: {  // 4
      // H4 = [0 0 -1 -1; -1 0 0 -1; 1 -1 0 0; 0 -1 -1 0]
      m1 = s;
      rot_right(m1, 1, t);
      m1 = t;
      m2 = d[0];
      xor_into(m2, m1);
      m3 = d[1];
      xor_into(m3, m2);
      m4 = d[3];
      xor_into(m4, m1);
      break;
    }
  }

  // extension parity: P3 = P(rows 4..M_b-1, cols K_b..K_b+3)
  std::vector<std::int16_t> P3(static_cast<std::size_t>(M_b - 4) * 4);
  for (int i = 4; i < M_b; ++i)
    for (int j = 0; j < 4; ++j) {
      const std::int16_t v = V[static_cast<std::size_t>(i) * Vcols + (K_b + j)];
      P3[static_cast<std::size_t>(i - 4) * 4 + j] = (v == -1) ? -1 : static_cast<std::int16_t>(v % Zc);
    }
  std::vector<BV> coreParity = {m1, m2, m3, m4};
  std::vector<BV> pext;
  block_multiply(P3.data(), M_b - 4, 4, Zc, coreParity, pext);
  for (int i = 0; i < M_b - 4; ++i) xor_into(pext[static_cast<std::size_t>(i)], d[static_cast<std::size_t>(4 + i)]);

  // assemble codeword: info, m1..m4, then extension parity (column-major)
  codeword.resize(static_cast<std::size_t>(prm.N));
  std::size_t pos = 0;
  for (int r = 0; r < K; ++r) codeword[pos++] = info[r];
  for (const BV* b : {&m1, &m2, &m3, &m4})
    for (int r = 0; r < Zc; ++r) codeword[pos++] = (*b)[static_cast<std::size_t>(r)];
  for (int i = 0; i < M_b - 4; ++i)
    for (int r = 0; r < Zc; ++r) codeword[pos++] = pext[static_cast<std::size_t>(i)][static_cast<std::size_t>(r)];
}

void ldpc_decode(const float* llr_in, int K, int bgn, int max_iter, float alpha, fvec& llr_out) {
  const LdpcParams prm = ldpc_params(bgn, K);
  const int Zc = prm.Zc, N_b = prm.N_b, M_b = prm.M_b, N = prm.N;
  const int set_idx = ldpc_set_index(Zc);
  const std::int16_t* V = base_matrix(bgn, set_idx);
  const std::size_t Vcols = static_cast<std::size_t>(N_b);

  // Per-layer edge lists (column, shift, edge id).
  struct Edge {
    int col;
    int shift;
    int edge_id;
  };
  std::vector<std::vector<Edge>> layers(static_cast<std::size_t>(M_b));
  int total_edges = 0;
  for (int i = 0; i < M_b; ++i)
    for (int j = 0; j < N_b; ++j)
      if (V[static_cast<std::size_t>(i) * Vcols + j] != -1) ++total_edges;
  int eid = 0;
  for (int i = 0; i < M_b; ++i) {
    for (int j = 0; j < N_b; ++j) {
      const std::int16_t v = V[static_cast<std::size_t>(i) * Vcols + j];
      if (v != -1) layers[static_cast<std::size_t>(i)].push_back({j, v % Zc, eid++});
    }
  }

  fvec R(static_cast<std::size_t>(total_edges) * Zc, 0.0f);
  llr_out.assign(llr_in, llr_in + N);

  for (int it = 0; it < max_iter; ++it) {
    for (int i = 0; i < M_b; ++i) {
      const auto& layer = layers[static_cast<std::size_t>(i)];
      const int deg = static_cast<int>(layer.size());
      if (deg == 0) continue;

      // per-check-node scratch
      std::vector<float> q(static_cast<std::size_t>(deg));
      std::vector<int> varidx(static_cast<std::size_t>(deg));

      for (int r = 0; r < Zc; ++r) {
        // gather Q and variable indices
        float min1 = 1e30f, min2 = 1e30f;
        int min1_idx = -1;
        int sign_prod = 1;
        for (int e = 0; e < deg; ++e) {
          const int v = layer[static_cast<std::size_t>(e)].col * Zc + ((r + layer[static_cast<std::size_t>(e)].shift) % Zc);
          varidx[static_cast<std::size_t>(e)] = v;
          const float qq = llr_out[static_cast<std::size_t>(v)] -
                            R[static_cast<std::size_t>(layer[static_cast<std::size_t>(e)].edge_id) * Zc + r];
          q[static_cast<std::size_t>(e)] = qq;
          const float aq = std::fabs(qq);
          if (aq < min1) {
            min2 = min1;
            min1 = aq;
            min1_idx = e;
          } else if (aq < min2) {
            min2 = aq;
          }
          if (qq < 0.f) sign_prod = -sign_prod;
        }

        for (int e = 0; e < deg; ++e) {
          const int v = varidx[static_cast<std::size_t>(e)];
          const float qq = q[static_cast<std::size_t>(e)];
          float mag = (e == min1_idx) ? min2 : min1;
          if (deg == 1) mag = std::fabs(qq);  // degree-1 pass-through
          int sign = (qq < 0.f) ? -sign_prod : sign_prod;
          const float rnew = alpha * static_cast<float>(sign) * mag;
          R[static_cast<std::size_t>(layer[static_cast<std::size_t>(e)].edge_id) * Zc + r] = rnew;
          llr_out[static_cast<std::size_t>(v)] = qq + rnew;
        }
      }
    }
  }
}

void ldpc_decode_bits(const float* llr_in, int K, int bgn, int max_iter, float alpha, bvec& info_bits) {
  fvec out;
  ldpc_decode(llr_in, K, bgn, max_iter, alpha, out);
  info_bits.resize(static_cast<std::size_t>(K));
  for (int i = 0; i < K; ++i) info_bits[static_cast<std::size_t>(i)] = out[static_cast<std::size_t>(i)] > 0.f ? 0u : 1u;
}

namespace {

int rm_k0(int bgn, int rv) {
  // k0 = table * Zc; table from TS 38.212 5.4.2 (with Ncb == N)
  static const int t[2][4] = {{0, 17, 33, 56}, {0, 13, 25, 43}};
  return t[bgn == 1 ? 0 : 1][rv];
}

}  // namespace

void ldpc_rate_match(const std::uint8_t* coded, int K, int F, int bgn, int E, int rv, int Qm, bvec& out) {
  const LdpcParams prm = ldpc_params(bgn, K);
  const int Zc = prm.Zc, N_b = prm.N_b;
  const int N = (N_b - 2) * Zc;  // punctured codeword length

  // bit selection from circular buffer, skipping filler bits.
  // punctured codeword = coded[2*Zc .. N_b*Zc-1]; filler survives at
  // [max(K-F-2*Zc,0) .. K-2*Zc-1] within the punctured codeword.
  const int k0 = rm_k0(bgn, rv) * Zc;
  const int filler_lo = std::max(K - F - 2 * Zc, 0);
  const int filler_hi = K - 2 * Zc;  // exclusive

  bvec e(static_cast<std::size_t>(E));
  int k = 0, j = 0;
  while (k < E) {
    const int pos = (k0 + j) % N;
    ++j;
    if (pos >= filler_lo && pos < filler_hi) continue;  // filler, skip
    e[static_cast<std::size_t>(k++)] = coded[static_cast<std::size_t>(2 * Zc + pos)];
  }

  // bit interleaving (5.4.2.2): write row-major into Qm columns, read column-major
  out.resize(static_cast<std::size_t>(E));
  const int rows = E / Qm;
  for (int i = 0; i < E; ++i) {
    const int r = i / Qm, c = i % Qm;
    out[static_cast<std::size_t>(i)] = e[static_cast<std::size_t>(c * rows + r)];
  }
}

void ldpc_rate_recover(const float* llr, int K, int F, int bgn, int E, int rv, int Qm, fvec& out) {
  const LdpcParams prm = ldpc_params(bgn, K);
  const int Zc = prm.Zc, N_b = prm.N_b;
  const int N = (N_b - 2) * Zc;

  // de-interleave
  std::vector<float> e(static_cast<std::size_t>(E));
  const int rows = E / Qm;
  for (int i = 0; i < E; ++i) {
    const int r = i / Qm, c = i % Qm;
    e[static_cast<std::size_t>(c * rows + r)] = llr[i];
  }

  // fill punctured codeword LLRs
  const int k0 = rm_k0(bgn, rv) * Zc;
  const int filler_lo = std::max(K - F - 2 * Zc, 0);
  const int filler_hi = K - 2 * Zc;

  std::vector<float> punct(static_cast<std::size_t>(N), 0.0f);
  int k = 0, j = 0;
  while (k < E) {
    const int pos = (k0 + j) % N;
    ++j;
    if (pos >= filler_lo && pos < filler_hi) continue;
    punct[static_cast<std::size_t>(pos)] = e[static_cast<std::size_t>(k++)];
  }
  for (int pos = filler_lo; pos < filler_hi; ++pos) punct[static_cast<std::size_t>(pos)] = 1000.0f;  // known 0

  // re-insert 2*Zc punctured systematic bits (LLR 0)
  out.assign(static_cast<std::size_t>(prm.N), 0.0f);
  for (int i = 0; i < N; ++i) out[static_cast<std::size_t>(2 * Zc + i)] = punct[static_cast<std::size_t>(i)];
}

}  // namespace phy::coding
