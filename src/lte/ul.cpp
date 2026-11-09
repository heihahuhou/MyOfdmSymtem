// phy/lte/ul.cpp
#include "phy/lte/ul.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "phy/dsp/fft.h"
#include "phy/nr/sequence.h"

namespace phy::lte {

namespace {

bool is_prime(int n) {
  if (n < 2) return false;
  for (int d = 2; d * d <= n; ++d)
    if (n % d == 0) return false;
  return true;
}

int largest_prime_below(int n) {
  for (int p = n - 1; p >= 2; --p)
    if (is_prime(p)) return p;
  throw std::runtime_error("largest_prime_below: none");
}

// LTE uplink base sequence r_u,v(n) = x_q(n mod N_ZC) with
//   q = floor(N_ZC*(u+1)/31 + 0.5) + v,  x_q(m) = exp(-j*pi*q*m*(m+1)/N_ZC).
void lte_base_sequence(int M_sc, int u, int v, int& qOut, int& nzcOut, cvec& r) {
  const int nzc = largest_prime_below(M_sc);
  int q = static_cast<int>(std::floor(static_cast<double>(nzc) * (u + 1) / 31.0 + 0.5)) + v;
  if (q < 1) q = 1;
  if (q > nzc - 1) q = nzc - 1;
  qOut = q;
  nzcOut = nzc;

  std::vector<cf> x(static_cast<std::size_t>(nzc));
  for (int m = 0; m < nzc; ++m) {
    const double phase = -kPiD * static_cast<double>(q) * static_cast<double>(m) * static_cast<double>(m + 1) /
                         static_cast<double>(nzc);
    x[static_cast<std::size_t>(m)] = cf(static_cast<float>(std::cos(phase)), static_cast<float>(std::sin(phase)));
  }
  r.resize(static_cast<std::size_t>(M_sc));
  for (int n = 0; n < M_sc; ++n) r[static_cast<std::size_t>(n)] = x[static_cast<std::size_t>(n % nzc)];
}

}  // namespace

int lte_scfdma_nfft(int n_rb) {
  const double need = 12.0 * static_cast<double>(n_rb) / 0.85;
  int nfft = 64;
  while (static_cast<double>(nfft) < need) nfft <<= 1;
  if (n_rb == 1) nfft = 128;  // M = 12 special case
  if (n_rb == 2) nfft = 128;
  return nfft;
}

void lte_ul_sequence(int m_sc, int u, int v, int n_cs, cvec& out, int* q_out, int* nzc_out) {
  int q = 0, nzc = 0;
  cvec r;
  lte_base_sequence(m_sc, u, v, q, nzc, r);
  if (q_out) *q_out = q;
  if (nzc_out) *nzc_out = nzc;
  const double alpha = 2.0 * kPiD * static_cast<double>(n_cs) / 12.0;
  out.resize(static_cast<std::size_t>(m_sc));
  for (int n = 0; n < m_sc; ++n) {
    const double ph = alpha * static_cast<double>(n);
    out[static_cast<std::size_t>(n)] = r[static_cast<std::size_t>(n)] *
                                       cf(static_cast<float>(std::cos(ph)), static_cast<float>(std::sin(ph)));
  }
}

void lte_pusch_dmrs(const LtePuschConfig& cfg, int n_rb_alloc, int prb_start, cvec& symbols,
                    std::vector<PuschDmrsSlotInfo>& slot_info) {
  (void)prb_start;
  const int Msc = 12 * n_rb_alloc;
  const int fss = (cfg.n_cell_id + cfg.seq_group) % 30;
  const std::uint32_t cinit = static_cast<std::uint32_t>(
      (cfg.n_cell_id / 30) * 32 + fss) & ((1u << 31) - 1u);

  symbols.clear();
  symbols.reserve(static_cast<std::size_t>(2 * Msc));
  slot_info.assign(2, PuschDmrsSlotInfo{});

  // Three distinct pseudo-random sequences per TS 36.211 5.5.1.3/5.5.1.4/5.5.1.5:
  //   group hopping  f_gh: c_init = floor(N_ID/30),        index 8*n_s
  //   sequence hop   v   : c_init = floor(N_ID/30)*32+f_ss, index n_s
  //   cyclic shift   nPRS: c_init = floor(N_ID/30)*32+f_ss, index 56*n_s (= 8*N_symb*n_s)
  nr::GoldSequence gGroup(static_cast<std::uint32_t>(cfg.n_cell_id / 30));
  nr::GoldSequence gSeq(cinit);

  // generate enough of both
  std::vector<std::uint8_t> groupBits(32, 0);
  std::vector<std::uint8_t> seqBits(512, 0);
  gGroup.generate(groupBits.data(), groupBits.size());
  gSeq.generate(seqBits.data(), seqBits.size());

  const bool useSeqHop = (cfg.hopping == "Sequence") && (Msc >= 36);
  const bool useGroupHop = (cfg.hopping == "Group");

  for (int ns = 0; ns < 2; ++ns) {
    // f_gh(n_s) = sum_{i=0..7} c(8*n_s + i) * 2^i, from the group-hopping sequence
    int fgh = 0;
    if (useGroupHop)
      for (int i = 0; i < 8; ++i) fgh += (groupBits[static_cast<std::size_t>(8 * ns + i)] << i);
    const int u = ((fgh % 30) + fss) % 30;

    // v: sequence hopping uses c(n_s)
    int v = 0;
    if (useSeqHop) v = seqBits[static_cast<std::size_t>(ns)];

    // n_PRS(n_s): cyclic shift hopping at index 8*N_symb*n_s
    int nPrs = 0;
    const int hopBase = 56 * ns;
    for (int i = 0; i < 8; ++i) nPrs += (seqBits[static_cast<std::size_t>(hopBase + i)] << i);
    // n1_DMRS comes from TS 36.211 Table 5.5.2.1.1-1, not directly from the CyclicShift field
    static const int kDmrsShift[8] = {0, 2, 3, 4, 6, 8, 9, 10};
    const int n1 = kDmrsShift[(cfg.cyclic_shift < 0 ? 0 : (cfg.cyclic_shift > 7 ? 7 : cfg.cyclic_shift))];
    const int ncs = (n1 + cfg.dyn_cyclic_shift + (nPrs % 12)) % 12;

    cvec r;
    int q = 0, nzc = 0;
    lte_ul_sequence(Msc, u, v, ncs, r, &q, &nzc);
    symbols.insert(symbols.end(), r.begin(), r.end());

    slot_info[static_cast<std::size_t>(ns)].u = u;
    slot_info[static_cast<std::size_t>(ns)].v = v;
    slot_info[static_cast<std::size_t>(ns)].q = q;
    slot_info[static_cast<std::size_t>(ns)].n_cs = ncs;
    slot_info[static_cast<std::size_t>(ns)].n_zc = nzc;
  }
}

void lte_pusch_scramble(bvec& bits, int rnti, int q, int ns) {
  const std::uint32_t cinit =
      (static_cast<std::uint32_t>(rnti) * 16384u + static_cast<std::uint32_t>(q) * 8192u +
       static_cast<std::uint32_t>(ns / 2)) &
      ((1u << 31) - 1u);
  nr::GoldSequence g(cinit);
  for (auto& b : bits) b ^= g.next();
}

void lte_pusch_descramble_llr(fvec& llr, int rnti, int q, int ns) {
  const std::uint32_t cinit =
      (static_cast<std::uint32_t>(rnti) * 16384u + static_cast<std::uint32_t>(q) * 8192u +
       static_cast<std::uint32_t>(ns / 2)) &
      ((1u << 31) - 1u);
  nr::GoldSequence g(cinit);
  for (std::size_t i = 0; i < llr.size(); ++i)
    if (g.next()) llr[i] = -llr[i];
}

void lte_scfdma_modulate(int n_rb_alloc, int prb_start, int n_rb_fft, bool extended_cp,
                         const std::vector<cf>& grid_symbols, int n_sym, cvec& out) {
  const int M = 12 * n_rb_alloc;
  const int N = lte_scfdma_nfft(n_rb_fft);
  if (static_cast<int>(grid_symbols.size()) != M * n_sym)
    throw std::runtime_error("lte_scfdma_modulate: symbol count mismatch");

  dsp::Fft dft(static_cast<std::size_t>(M));
  dsp::Fft fft(static_cast<std::size_t>(N));
  std::vector<cf> dftBuf(static_cast<std::size_t>(M));
  std::vector<cf> spec(static_cast<std::size_t>(N));

  const int slotSyms = extended_cp ? 6 : 7;
  const int cpLong = 160 * N / 2048;
  const int cpShort = 144 * N / 2048;
  const int cpExt = 512 * N / 2048;

  out.clear();
  for (int l = 0; l < n_sym; ++l) {
    for (int i = 0; i < M; ++i) dftBuf[static_cast<std::size_t>(i)] = grid_symbols[static_cast<std::size_t>(l) * static_cast<std::size_t>(M) + static_cast<std::size_t>(i)];
    dft.forward(dftBuf.data());  // DFT spreading (unnormalised, as in TS 36.211 5.5.3.1)
    std::fill(spec.begin(), spec.end(), cf(0.f, 0.f));
    for (int i = 0; i < M; ++i) {
      const int bin = ((prb_start * 12 + i - N / 2) % N + N) % N;
      spec[static_cast<std::size_t>(bin)] = dftBuf[static_cast<std::size_t>(i)];
    }
    fft.inverse(spec.data());  // includes 1/N

    int cp = extended_cp ? cpExt : ((l % slotSyms) == 0 ? cpLong : cpShort);
    for (int i = N - cp; i < N; ++i) out.push_back(spec[static_cast<std::size_t>(i)]);
    for (int i = 0; i < N; ++i) out.push_back(spec[static_cast<std::size_t>(i)]);
  }
}

}  // namespace phy::lte
