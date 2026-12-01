// phy/coding/polar.cpp
#include "phy/coding/polar.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

#include "phy/coding/nr_tables.h"

namespace phy::coding {

namespace {

// TS 38.212 Table 5.3.1.1-1: input interleaver pattern for K_ilmax = 164.
constexpr std::array<int, 164> kInterleavePat = {
    0,  2,  4,  7,  9,  14, 19, 20, 24, 25, 26, 28, 31, 34, 42, 45, 49, 50, 51, 53, 54, 56, 58, 59,
    61, 62, 65, 66, 67, 69, 70, 71, 72, 76, 77, 81, 82, 83, 87, 88, 89, 91, 93, 95, 98, 101, 104, 106,
    108, 110, 111, 113, 115, 118, 119, 120, 122, 123, 126, 127, 129, 132, 134, 138, 139, 140, 1, 3, 5,
    8,  10, 15, 21, 27, 29, 32, 35, 43, 46, 52, 55, 57, 60, 63, 68, 73, 78, 84, 90, 92, 94, 96, 99, 102,
    105, 107, 109, 112, 114, 116, 121, 124, 128, 130, 133, 135, 141, 6,  11, 16, 22, 30, 33, 36, 44, 47,
    64, 74, 79, 85, 97, 100, 103, 117, 125, 131, 136, 142, 12, 17, 23, 37, 48, 75, 80, 86, 137, 143, 13,
    18, 38, 144, 39, 145, 40, 146, 41, 147, 148, 149, 150, 151, 152, 153, 154, 155, 156, 157, 158, 159,
    160, 161, 162, 163};

// TS 38.212 Table 5.4.1.1-1: sub-block interleaver pattern (32 entries).
constexpr std::array<int, 32> kSubblockPat = {0,  1,  2,  4,  3,  5,  6,  7,  8,  16, 9,  17, 10, 18, 11, 19,
                                              12, 20, 13, 21, 14, 22, 15, 23, 24, 25, 26, 28, 27, 29, 30, 31};

int popcount(int x) {
  int c = 0;
  while (x) {
    c += x & 1;
    x >>= 1;
  }
  return c;
}

// Info bit positions in ASCENDING index order (excluding parity-check bits for PC-Polar).
// NR places the interleaved info bits at info positions in increasing index order
// (u(F==0) = inIntr), NOT in reliability order.
std::vector<int> info_indices_ascending(const PolarInfo& info) {
  std::vector<int> idx;
  idx.reserve(static_cast<std::size_t>(info.K));
  for (int i = 0; i < info.N; ++i)
    if (!info.frozen[static_cast<std::size_t>(i)] &&
        std::find(info.qPC.begin(), info.qPC.end(), i) == info.qPC.end())
      idx.push_back(i);
  return idx;
}

}  // namespace

int polar_get_n(int K, int E, int nMax) {
  const int cl2e = static_cast<int>(std::ceil(std::log2(static_cast<double>(E))));
  int n1;
  if (E <= static_cast<int>((9.0 / 8.0) * std::pow(2.0, cl2e - 1)) && (static_cast<double>(K) / E < 9.0 / 16.0))
    n1 = cl2e - 1;
  else
    n1 = cl2e;
  const double rmin = 1.0 / 8.0;
  const int n2 = static_cast<int>(std::ceil(std::log2(K / rmin)));
  const int nMin = 5;
  return std::max(std::min({n1, n2, nMax}), nMin);
}

std::vector<int> polar_input_interleave(int K) {
  std::vector<int> pi;
  pi.reserve(static_cast<std::size_t>(K));
  const int off = 164 - K;
  for (int m = 0; m < 164; ++m)
    if (kInterleavePat[static_cast<std::size_t>(m)] >= off) pi.push_back(kInterleavePat[static_cast<std::size_t>(m)] - off);
  return pi;
}

std::vector<int> polar_subblock_interleave(int N) {
  std::vector<int> jn(static_cast<std::size_t>(N));
  const int B = N / 32;
  for (int n = 0; n < N; ++n) {
    const int i = (32 * n) / N;
    jn[static_cast<std::size_t>(n)] = kSubblockPat[static_cast<std::size_t>(i)] * B + (n % B);
  }
  return jn;
}

void polar_construct(int K, int E, int nMax, PolarInfo& info) {
  const int N = 1 << polar_get_n(K, E, nMax);
  info.K = K;
  info.E = E;
  info.N = N;
  info.n = static_cast<int>(std::log2(N));

  const bool pc = (K >= 18 && K <= 25);
  info.nPC = pc ? 3 : 0;
  const int nPCwm = (pc && (E - K > 189)) ? 1 : 0;

  // reliability sequence filtered to < N, ascending reliability (0-based)
  std::vector<int> qSeq;
  for (auto v : nr_tables::polar_reliability)
    if (static_cast<int>(v) < N) qSeq.push_back(v);

  const std::vector<int> jn = polar_subblock_interleave(N);

  // indices frozen by rate matching
  std::vector<int> qFtmp;
  if (E < N) {
    if (static_cast<double>(K) / E <= 7.0 / 16.0) {
      for (int i = 0; i < N - E; ++i) qFtmp.push_back(jn[static_cast<std::size_t>(i)]);
      int uLim;
      if (E >= 3 * N / 4) uLim = static_cast<int>(std::ceil(3.0 * N / 4 - E / 2.0));
      else uLim = static_cast<int>(std::ceil(9.0 * N / 16 - E / 4.0));
      for (int i = 0; i < uLim; ++i) qFtmp.push_back(i);
      std::sort(qFtmp.begin(), qFtmp.end());
      qFtmp.erase(std::unique(qFtmp.begin(), qFtmp.end()), qFtmp.end());
    } else {
      for (int i = E; i < N; ++i) qFtmp.push_back(jn[static_cast<std::size_t>(i)]);
    }
  }

  // qI: K+nPC most reliable indices not frozen
  std::vector<int>& qI = info.qI;
  qI.clear();
  for (auto it = qSeq.rbegin(); it != qSeq.rend(); ++it) {
    if (std::find(qFtmp.begin(), qFtmp.end(), *it) != qFtmp.end()) continue;
    qI.push_back(*it);
    if (static_cast<int>(qI.size()) == K + info.nPC) break;
  }

  // frozen vector
  info.frozen.assign(static_cast<std::size_t>(N), 0);
  for (int idx : qSeq)
    if (std::find(qI.begin(), qI.end(), idx) == qI.end()) info.frozen[static_cast<std::size_t>(idx)] = 1;

  // parity-check bit indices
  info.qPC.clear();
  if (info.nPC > 0) {
    for (int t = 0; t < info.nPC - nPCwm; ++t) info.qPC.push_back(qI[static_cast<std::size_t>(K + info.nPC - 1 - t)]);
    if (nPCwm > 0) {
      int minwt = 1 << 30;
      int chosen = -1;
      for (int t = 0; t < K; ++t) {
        const int idx = qI[static_cast<std::size_t>(t)];
        const int wt = 1 << popcount(idx);
        if (wt < minwt) {
          minwt = wt;
          chosen = idx;
        }
      }
      info.qPC.push_back(chosen);
    }
  }
}

void polar_encode_mother(const std::uint8_t* msg, int K, int E, int nMax, bool iIL, bvec& coded) {
  PolarInfo info;
  polar_construct(K, E, nMax, info);
  const int N = info.N, n = info.n;

  std::vector<int> pi;
  bvec inIntr(K);
  if (iIL) {
    pi = polar_input_interleave(K);
    for (int k = 0; k < K; ++k) inIntr[static_cast<std::size_t>(k)] = msg[static_cast<std::size_t>(pi[static_cast<std::size_t>(k)])];
  } else {
    inIntr.assign(msg, msg + K);
  }

  // build u
  bvec u(static_cast<std::size_t>(N), 0);
  if (info.nPC == 0) {
    const std::vector<int> idx = info_indices_ascending(info);
    for (int k = 0; k < K; ++k) u[static_cast<std::size_t>(idx[static_cast<std::size_t>(k)])] = inIntr[static_cast<std::size_t>(k)];
  } else {
    int y0 = 0, y1 = 0, y2 = 0, y3 = 0, y4 = 0;
    int k = 0;
    for (int idx = 0; idx < N; ++idx) {
      const int yt = y0;
      y0 = y1;
      y1 = y2;
      y2 = y3;
      y3 = y4;
      y4 = yt;
      if (info.frozen[static_cast<std::size_t>(idx)]) {
        u[static_cast<std::size_t>(idx)] = 0;
      } else {
        if (std::find(info.qPC.begin(), info.qPC.end(), idx) != info.qPC.end()) {
          u[static_cast<std::size_t>(idx)] = static_cast<std::uint8_t>(y0);
        } else {
          u[static_cast<std::size_t>(idx)] = inIntr[static_cast<std::size_t>(k)];
          ++k;
          y0 ^= u[static_cast<std::size_t>(idx)];
        }
      }
    }
  }

  // polar transform (in-place butterfly): d = u * F^{otimes n}
  coded = u;
  for (int stage = 0; stage < n; ++stage) {
    const int step = 1 << stage;
    for (int i = 0; i < N; i += 2 * step)
      for (int j = 0; j < step; ++j) coded[static_cast<std::size_t>(i + j)] ^= coded[static_cast<std::size_t>(i + j + step)];
  }
}

void polar_rate_match(const bvec& coded, int K, int E, bvec& out) {
  const int N = static_cast<int>(coded.size());
  const std::vector<int> jn = polar_subblock_interleave(N);
  bvec y(static_cast<std::size_t>(N));
  for (int i = 0; i < N; ++i) y[static_cast<std::size_t>(i)] = coded[static_cast<std::size_t>(jn[static_cast<std::size_t>(i)])];

  out.resize(static_cast<std::size_t>(E));
  if (E >= N) {
    for (int k = 0; k < E; ++k) out[static_cast<std::size_t>(k)] = y[static_cast<std::size_t>(k % N)];
  } else if (static_cast<double>(K) / E <= 7.0 / 16.0) {
    for (int k = 0; k < E; ++k) out[static_cast<std::size_t>(k)] = y[static_cast<std::size_t>(N - E + k)];
  } else {
    for (int k = 0; k < E; ++k) out[static_cast<std::size_t>(k)] = y[static_cast<std::size_t>(k)];
  }
}

void polar_encode(const std::uint8_t* msg, int K, int E, int nMax, bool iIL, bvec& out) {
  bvec coded;
  polar_encode_mother(msg, K, E, nMax, iIL, coded);
  polar_rate_match(coded, K, E, out);
}

namespace {

// EXACT f-node: LLR of x XOR y = 2*atanh(tanh(x/2)*tanh(y/2)).
// The min-sum shortcut sign*min(|x|,|y|) overestimates small LLRs badly (it is ~20x too
// large when |x|,|y| << 1), which pushes SC decoding ~10 dB off at low SNR. The exact form
// costs two tanh/atanh per node and is well worth it.
inline float f_llr(float x, float y) {
  const float tx = std::tanh(0.5f * x);
  const float ty = std::tanh(0.5f * y);
  float z = tx * ty;
  z = std::max(-0.9999999f, std::min(0.9999999f, z));
  return 2.f * std::atanh(z);
}

// In-place polar transform x = x * F^{otimes n} (Arikan butterfly).
void polar_transform(bvec& x, int n) {
  const int N = 1 << n;
  for (int stage = 0; stage < n; ++stage) {
    const int step = 1 << stage;
    for (int i = 0; i < N; i += 2 * step)
      for (int j = 0; j < step; ++j)
        x[static_cast<std::size_t>(i + j)] ^= x[static_cast<std::size_t>(i + j + step)];
  }
}

// Recursive SC decode: llr[0..N) -> u (appended), frozen has global indices.
// d = [enc(u1) XOR enc(u2), enc(u2)], so once u1 is known the second half is refined with
// the known partial sum e1 = enc(u1):   LLR_e2[i] = (1 - 2*e1[i]) * llr[i] + llr[i+h].
// Dropping that g-term discards half the information at every tree level (≈12 dB loss here).
void sc_rec(const float* llr, int N, const bvec& frozen, int offset, bvec& u) {
  if (N == 1) {
    u.push_back(frozen[static_cast<std::size_t>(offset)] ? 0 : static_cast<std::uint8_t>(llr[0] < 0.f ? 1 : 0));
    return;
  }
  const int h = N / 2;
  std::vector<float> a(static_cast<std::size_t>(h));
  for (int i = 0; i < h; ++i) a[static_cast<std::size_t>(i)] = f_llr(llr[i], llr[i + h]);

  bvec u1;
  sc_rec(a.data(), h, frozen, offset, u1);

  // e1 = enc(u1) via the polar transform of u1 (length h)
  bvec e1 = u1;
  int log2h = 0;
  while ((1 << log2h) < h) ++log2h;
  polar_transform(e1, log2h);

  std::vector<float> b(static_cast<std::size_t>(h));
  for (int i = 0; i < h; ++i)
    b[static_cast<std::size_t>(i)] =
        (1.f - 2.f * static_cast<float>(e1[static_cast<std::size_t>(i)])) * llr[i] + llr[i + h];

  bvec u2;
  sc_rec(b.data(), h, frozen, offset + h, u2);

  u = std::move(u1);
  u.insert(u.end(), u2.begin(), u2.end());
}

}  // namespace

void polar_decode_sc(const float* llr_in, int K, int E, int nMax, bool iIL, bvec& out) {
  PolarInfo info;
  polar_construct(K, E, nMax, info);
  const int N = info.N;

  // rate recovery -> mother-code LLRs (length N)
  const std::vector<int> jn = polar_subblock_interleave(N);
  std::vector<float> yllr(static_cast<std::size_t>(N), 0.f);
  const float kInf = 1000.0f;
  if (E >= N) {
    for (int k = 0; k < E; ++k) yllr[static_cast<std::size_t>(k % N)] += llr_in[k];
  } else if (static_cast<double>(K) / E <= 7.0 / 16.0) {
    // puncturing: the punctured code bits are ERASED (LLR 0), not known zeros. Marking them
    // as +Inf lets the g-node turn an erasure into a hard -Inf decision.
    for (int k = 0; k < E; ++k) yllr[static_cast<std::size_t>(N - E + k)] = llr_in[k];
  } else {
    for (int k = 0; k < E; ++k) yllr[static_cast<std::size_t>(k)] = llr_in[k];
    for (int i = E; i < N; ++i) yllr[static_cast<std::size_t>(i)] = kInf;
  }
  // de-sub-block-interleave
  std::vector<float> llrN(static_cast<std::size_t>(N));
  for (int i = 0; i < N; ++i) llrN[static_cast<std::size_t>(jn[static_cast<std::size_t>(i)])] = yllr[static_cast<std::size_t>(i)];

  bvec u;
  sc_rec(llrN.data(), N, info.frozen, 0, u);

  // extract info bits and de-interleave
  out.resize(static_cast<std::size_t>(K));
  const std::vector<int> idx = info_indices_ascending(info);
  std::vector<int> pi;
  if (iIL) pi = polar_input_interleave(K);
  for (int k = 0; k < K; ++k) {
    const int src = idx[static_cast<std::size_t>(k)];
    const int dst = iIL ? pi[static_cast<std::size_t>(k)] : k;
    out[static_cast<std::size_t>(dst)] = u[static_cast<std::size_t>(src)];
  }
}

// ---- SCL decoding ----
namespace {

// A single SCL path: decoded source bits u (length N, filled in bit order) and a path metric.
struct SclPath {
  bvec u;         // decoded source bits (N bits)
  float pm = 0.f; // path metric (lower = more likely)
};

// Recursively compute the LLR of bit position `target` given the node's LLR array (length len)
// and the partial sums from already-decoded bits in `u`. `node_off` is the node's start bit.
// Each path descends independently using its own u for the g-layer partial sums.
float scl_bit_llr(const float* llr, int len, int node_off, int target, const bvec& u) {
  if (len == 1) return llr[0];
  const int h = len / 2;
  if (target < node_off + h) {
    // left sub-tree: f-layer
    std::vector<float> a(static_cast<std::size_t>(h));
    for (int i = 0; i < h; ++i) a[static_cast<std::size_t>(i)] = f_llr(llr[i], llr[i + h]);
    return scl_bit_llr(a.data(), h, node_off, target, u);
  } else {
    // right sub-tree: partial sum e1 = enc(u[node_off .. node_off+h-1])
    bvec u1(u.begin() + static_cast<std::ptrdiff_t>(node_off),
            u.begin() + static_cast<std::ptrdiff_t>(node_off + h));
    int log2h = 0;
    while ((1 << log2h) < h) ++log2h;
    for (int stage = 0; stage < log2h; ++stage) {
      const int step = 1 << stage;
      for (int i = 0; i < h; i += 2 * step)
        for (int j = 0; j < step; ++j)
          u1[static_cast<std::size_t>(i + j)] ^= u1[static_cast<std::size_t>(i + j + step)];
    }
    std::vector<float> b(static_cast<std::size_t>(h));
    for (int i = 0; i < h; ++i)
      b[static_cast<std::size_t>(i)] =
          (1.f - 2.f * static_cast<float>(u1[static_cast<std::size_t>(i)])) * llr[i] + llr[i + h];
    return scl_bit_llr(b.data(), h, node_off + h, target, u);
  }
}

}  // namespace

void polar_decode_scl(const float* llr_in, int K, int E, int nMax, bool iIL, int list_size,
                      bvec& out, std::vector<float>* pms) {
  if (list_size <= 1) {
    polar_decode_sc(llr_in, K, E, nMax, iIL, out);
    if (pms) *pms = {0.f};
    return;
  }

  PolarInfo info;
  polar_construct(K, E, nMax, info);
  const int N = info.N;

  // rate recovery -> mother-code LLRs (identical to SC path)
  const std::vector<int> jn = polar_subblock_interleave(N);
  std::vector<float> yllr(static_cast<std::size_t>(N), 0.f);
  const float kInf = 1000.0f;
  if (E >= N) {
    for (int k = 0; k < E; ++k) yllr[static_cast<std::size_t>(k % N)] += llr_in[k];
  } else if (static_cast<double>(K) / E <= 7.0 / 16.0) {
    for (int k = 0; k < E; ++k) yllr[static_cast<std::size_t>(N - E + k)] = llr_in[k];
  } else {
    for (int k = 0; k < E; ++k) yllr[static_cast<std::size_t>(k)] = llr_in[k];
    for (int i = E; i < N; ++i) yllr[static_cast<std::size_t>(i)] = kInf;
  }
  std::vector<float> llrN(static_cast<std::size_t>(N));
  for (int i = 0; i < N; ++i) llrN[static_cast<std::size_t>(jn[static_cast<std::size_t>(i)])] = yllr[static_cast<std::size_t>(i)];

  // Standard successive-cancellation list: process bits in natural order 0..N-1. For each bit,
  // compute its LLR per surviving path (using that path's partial sums), then split/prune.
  std::vector<SclPath> paths(1);
  paths[0].u.assign(static_cast<std::size_t>(N), 0);
  paths[0].pm = 0.f;

  for (int bit = 0; bit < N; ++bit) {
    const bool frozen = info.frozen[static_cast<std::size_t>(bit)] != 0;
    const bool is_pc = std::find(info.qPC.begin(), info.qPC.end(), bit) != info.qPC.end();

    if (frozen) {
      for (auto& p : paths) p.u[static_cast<std::size_t>(bit)] = 0;
      continue;
    }
    (void)is_pc;  // PC bits are decoded as ordinary info bits here (matches the SC decoder)

    // Compute the LLR of this bit for each path and split into 0/1 candidates.
    std::vector<SclPath> next;
    next.reserve(paths.size() * 2);
    for (const auto& p : paths) {
      const float l = scl_bit_llr(llrN.data(), N, 0, bit, p.u);
      // PM update (Tal-Vardy): LLR = ln P(u=0)/P(u=1), so bit 0 -> +max(0,-l), bit 1 -> +max(0,+l).
      const float pm0 = p.pm + std::max(0.f, -l);
      const float pm1 = p.pm + std::max(0.f, l);
      SclPath a = p; a.u[static_cast<std::size_t>(bit)] = 0; a.pm = pm0;
      SclPath b = p; b.u[static_cast<std::size_t>(bit)] = 1; b.pm = pm1;
      next.push_back(std::move(a));
      next.push_back(std::move(b));
    }
    if (static_cast<int>(next.size()) > list_size) {
      std::sort(next.begin(), next.end(), [](const SclPath& x, const SclPath& y) { return x.pm < y.pm; });
      next.resize(static_cast<std::size_t>(list_size));
    }
    paths = std::move(next);
  }

  // Select the best path (smallest PM) and extract info bits.
  const SclPath& best = paths.front();
  out.resize(static_cast<std::size_t>(K));
  const std::vector<int> idx = info_indices_ascending(info);
  std::vector<int> pi;
  if (iIL) pi = polar_input_interleave(K);
  for (int k = 0; k < K; ++k) {
    const int src = idx[static_cast<std::size_t>(k)];
    const int dst = iIL ? pi[static_cast<std::size_t>(k)] : k;
    out[static_cast<std::size_t>(dst)] = best.u[static_cast<std::size_t>(src)];
  }

  if (pms) {
    pms->clear();
    for (const auto& p : paths) pms->push_back(p.pm);
  }
}

}  // namespace phy::coding
