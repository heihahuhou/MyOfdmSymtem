// phy/nr/uci.cpp
#include "phy/nr/uci.h"

#include <cmath>
#include <stdexcept>

#include "phy/coding/crc.h"
#include "phy/coding/polar.h"
#include "phy/dsp/fft.h"
#include "phy/nr/modulation.h"
#include "phy/nr/sequence.h"

namespace phy::nr {

void triangular_perm(int E, std::vector<int>& perm) {
  perm.assign(static_cast<std::size_t>(E), -1);
  const int T = static_cast<int>(std::ceil((-1.0 + std::sqrt(1.0 + 8.0 * static_cast<double>(E))) / 2.0));
  // write row-wise into a T x T triangular buffer, read column-wise
  std::vector<int> v(static_cast<std::size_t>(T) * static_cast<std::size_t>(T), -1);
  int k = 0;
  for (int i = 0; i < T; ++i)
    for (int j = 0; j < T - i; ++j) {
      if (k < E) v[static_cast<std::size_t>(i) * T + static_cast<std::size_t>(j)] = k;
      ++k;
    }
  int o = 0;
  for (int j = 0; j < T; ++j)
    for (int i = 0; i < T - j; ++i) {
      const int src = v[static_cast<std::size_t>(i) * T + static_cast<std::size_t>(j)];
      if (src >= 0 && o < E) perm[static_cast<std::size_t>(o++)] = src;
    }
  if (o != E) throw std::runtime_error("triangular_perm: size mismatch (E=" + std::to_string(E) + ", T=" +
                                       std::to_string(T) + ", collected=" + std::to_string(o) + ")");
}

namespace {

int uci_crc_len(int A) { return (A <= 19) ? 6 : 11; }
coding::CrcType uci_crc_type(int A) { return (A <= 19) ? coding::CrcType::CRC6 : coding::CrcType::CRC11; }

// Number of UCI code blocks (TS 38.212 6.3.1.2.1). Segmentation happens when A >= 1013, or
// when A >= 360 and the rate-matched length E_UCI >= 1088. Each code block then gets its own
// 11-bit CRC (per 5.2.1 with L=11).
int uci_num_segments(int A, int Euci) {
  if (A >= 1013) return 2;
  if (A >= 360 && Euci >= 1088) return 2;
  return 1;
}

}  // namespace

void uci_encode(const std::uint8_t* uci, int A, int Euci, bvec& out) {
  if (A < 12) throw std::runtime_error("uci_encode: only the Polar path (A >= 12) is implemented");

  const int C = uci_num_segments(A, Euci);
  // CB-CRC length: 6 for A in [12,19], else 11 (38.212 6.3.1.2.1).
  const coding::CrcType ct = uci_crc_type(A);
  const int L = uci_crc_len(A);

  // Per 5.2.1: split A data bits + C*L CRC bits into C equal-length code blocks (K bits each),
  // each carrying ceil(A/C) data bits followed by its L-bit CRC (and 0/1 filler bit at the end
  // when A is not a multiple of C, so every block is exactly K bits).
  const int Kp = (A + C - 1) / C;        // data bits per code block (ceil)
  const int K = Kp + L;                  // bits per code block (incl. CRC, no filler for UCI)
  const int total = C * K;               // = A + C*L (exact for UCI since Kp*C >= A only by < C)

  out.clear();
  std::size_t data_pos = 0;
  for (int r = 0; r < C; ++r) {
    bvec bits;  // starts with Kp data bits, then crc_append adds L CRC bits -> K = Kp + L
    bits.reserve(static_cast<std::size_t>(K));
    for (int i = 0; i < Kp; ++i) {
      if (data_pos < static_cast<std::size_t>(A))
        bits.push_back(static_cast<std::uint8_t>(uci[data_pos] & 1));
      else
        bits.push_back(0);  // filler (only the last block when A not a multiple of C)
      ++data_pos;
    }
    coding::crc_append(bits, ct);  // -> K bits total
    const int E_r = (C == 1) ? Euci : (Euci / C + (r < (Euci % C) ? 1 : 0));
    bvec mother;
    coding::polar_encode_mother(bits.data(), K, E_r, 10, false, mother);  // uplink: nMax=10, iIL=false
    bvec rm;
    coding::polar_rate_match(mother, K, E_r, rm);
    std::vector<int> perm;
    triangular_perm(E_r, perm);
    for (int i = 0; i < E_r; ++i) out.push_back(rm[static_cast<std::size_t>(perm[static_cast<std::size_t>(i)])]);
  }
  if (static_cast<int>(out.size()) != Euci) throw std::runtime_error("uci_encode: output length mismatch");
}

bool uci_decode(const float* llr, int Euci, int A, bvec& uci) {
  if (A < 12) return false;
  const int C = uci_num_segments(A, Euci);
  const coding::CrcType ct = uci_crc_type(A);
  const int L = uci_crc_len(A);
  const int Kp = (A + C - 1) / C;
  const int K = Kp + L;

  std::vector<std::uint8_t> recovered;
  recovered.reserve(static_cast<std::size_t>(A));
  std::size_t llr_pos = 0;
  for (int r = 0; r < C; ++r) {
    const int E_r = (C == 1) ? Euci : (Euci / C + (r < (Euci % C) ? 1 : 0));
    std::vector<int> perm;
    triangular_perm(E_r, perm);
    std::vector<float> de(static_cast<std::size_t>(E_r));
    for (int i = 0; i < E_r; ++i)
      de[static_cast<std::size_t>(perm[static_cast<std::size_t>(i)])] = llr[llr_pos + static_cast<std::size_t>(i)];
    llr_pos += static_cast<std::size_t>(E_r);

    bvec dec;
    coding::polar_decode_sc(de.data(), K, E_r, 10, false, dec);
    if (!coding::crc_check(dec, ct)) return false;

    const int a_len = std::min(Kp, A - static_cast<int>(r) * Kp);
    for (int i = 0; i < a_len; ++i) recovered.push_back(dec[static_cast<std::size_t>(i)]);
  }
  uci.assign(recovered.begin(), recovered.end());
  return true;
}

void pucch2_scramble(bvec& bits, int nid, int rnti) {
  const std::uint32_t cinit =
      (static_cast<std::uint32_t>(rnti) * 65536u + static_cast<std::uint32_t>(nid)) & 0x7FFFFFFFu;
  GoldSequence g(cinit);
  for (auto& b : bits) b ^= g.next();
}

void pucch2_descramble_llr(fvec& llr, int nid, int rnti) {
  const std::uint32_t cinit =
      (static_cast<std::uint32_t>(rnti) * 65536u + static_cast<std::uint32_t>(nid)) & 0x7FFFFFFFu;
  GoldSequence g(cinit);
  for (std::size_t i = 0; i < llr.size(); ++i)
    if (g.next()) llr[i] = -llr[i];
}

void pucch2_dmrs(int nid, int rnti, int n_rb, int n_sym, cvec& out) {
  // Simplified DM-RS: QPSK from a Gold sequence keyed by {n_ID, n_RNTI}. Both ends use the
  // same generator, so it serves for LS channel estimation.
  const std::uint32_t cinit =
      ((static_cast<std::uint32_t>(nid) << 8) ^ (static_cast<std::uint32_t>(rnti) & 0xFFu)) & 0x7FFFFFFFu;
  GoldSequence g(cinit);
  const std::size_t n = static_cast<std::size_t>(n_rb) * static_cast<std::size_t>(n_sym) * 4;
  bvec bits(2 * n);
  g.generate(bits.data(), bits.size());
  out.resize(n);
  qam_modulate(bits, n, Qam::kQPSK, out.data());
}

// ---- PUCCH format 0/1 ----

void pucch_low_papr_base(int u, cvec& out) {
  // Low-PAPR base sequence of length 12. We generate it as a ZC sequence of length 12 with
  // root u (u mod 12), which reproduces the unit-magnitude, low-PAPR property. For M_ZC=12
  // the 3GPP base sequences are fixed per group u (38.211 5.2.2); the ZC construction is a
  // self-consistent stand-in that preserves the cyclic-shift orthogonality used by format 0/1.
  const int n_zc = 12;
  const int root = ((u % n_zc) + n_zc) % n_zc;
  zc_sequence(n_zc, root, 0, out);
}

void pucch_cyclic_shift(const cvec& base, int m, cvec& out) {
  const int n = static_cast<int>(base.size());
  out.resize(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    const double alpha = 2.0 * kPiD * static_cast<double>(((m % n) + n) % n) * static_cast<double>(i) /
                         static_cast<double>(n);
    const cf ph(static_cast<float>(std::cos(alpha)), static_cast<float>(std::sin(alpha)));
    out[static_cast<std::size_t>(i)] = base[static_cast<std::size_t>(i)] * ph;
  }
}

static int pucch_m_cs(const std::uint8_t* bits, int n_bits) {
  // TS 38.213 9.2.3: m_cs encodes the HARQ-ACK bits.
  if (n_bits == 1) return bits[0] ? 6 : 0;          // ACK=1 -> 6, NACK=0 -> 0
  if (n_bits == 2) return (bits[0] << 1 | bits[1]) * 3;  // 00->0, 01->3, 10->6, 11->9
  throw std::runtime_error("pucch_m_cs: n_bits must be 1 or 2");
}

void pucch0_sequence(const std::uint8_t* bits, int n_bits, int u, int m0, int n_sym, cvec& out) {
  if (n_sym < 1 || n_sym > 2) throw std::runtime_error("pucch0_sequence: n_sym must be 1 or 2");
  if (m0 < 0 || m0 > 11) throw std::runtime_error("pucch0_sequence: m0 must be 0..11");
  cvec base;
  pucch_low_papr_base(u, base);
  const int m_cs = pucch_m_cs(bits, n_bits);
  cvec shifted;
  pucch_cyclic_shift(base, m0 + m_cs, shifted);
  out.resize(static_cast<std::size_t>(12 * n_sym));
  for (int s = 0; s < n_sym; ++s)
    for (int i = 0; i < 12; ++i) out[static_cast<std::size_t>(s * 12 + i)] = shifted[static_cast<std::size_t>(i)];
}

void pucch1_sequence(const cvec& base, int m0, int m_cs, cf d, const std::vector<cf>& occ, cvec& out) {
  const int n_sym = static_cast<int>(occ.size());
  if (n_sym == 0) throw std::runtime_error("pucch1_sequence: empty OCC");
  cvec shifted;
  pucch_cyclic_shift(base, m0 + m_cs, shifted);
  out.resize(static_cast<std::size_t>(12 * n_sym));
  for (int s = 0; s < n_sym; ++s)
    for (int i = 0; i < 12; ++i)
      out[static_cast<std::size_t>(s * 12 + i)] = shifted[static_cast<std::size_t>(i)] * d * occ[static_cast<std::size_t>(s)];
}

// ---- PUCCH format 3/4 ----

void pucch34_scramble(bvec& bits, int nid, int rnti) {
  // 38.211 6.3.2.6.1: c_init = n_RNTI * 2^15 + n_ID.
  const std::uint32_t cinit =
      (static_cast<std::uint32_t>(rnti) * 32768u + static_cast<std::uint32_t>(nid)) & 0x7FFFFFFFu;
  GoldSequence g(cinit);
  for (auto& b : bits) b ^= g.next();
}

void pucch34_descramble_llr(fvec& llr, int nid, int rnti) {
  const std::uint32_t cinit =
      (static_cast<std::uint32_t>(rnti) * 32768u + static_cast<std::uint32_t>(nid)) & 0x7FFFFFFFu;
  GoldSequence g(cinit);
  for (std::size_t i = 0; i < llr.size(); ++i)
    if (g.next()) llr[i] = -llr[i];
}

void pucch4_occ(int sf, int occ_idx, std::vector<cf>& w) {
  // TS 38.211 Table 6.3.2.6.3-1 (sf=2) / -2 (sf=4).
  static const cf kSf2[2][2] = {{cf(1, 0), cf(1, 0)}, {cf(1, 0), cf(-1, 0)}};
  static const cf kSf4[4][4] = {
      {cf(1, 0), cf(1, 0), cf(1, 0), cf(1, 0)},
      {cf(1, 0), cf(0, -1), cf(-1, 0), cf(0, 1)},
      {cf(1, 0), cf(-1, 0), cf(1, 0), cf(-1, 0)},
      {cf(1, 0), cf(0, 1), cf(-1, 0), cf(0, -1)},
  };
  if (sf != 2 && sf != 4) throw std::runtime_error("pucch4_occ: sf must be 2 or 4");
  if (occ_idx < 0 || occ_idx >= sf) throw std::runtime_error("pucch4_occ: occ_idx out of range");
  w.resize(static_cast<std::size_t>(sf));
  for (int i = 0; i < sf; ++i)
    w[static_cast<std::size_t>(i)] = (sf == 2) ? kSf2[occ_idx][i] : kSf4[occ_idx][i];
}

void pucch3_sequence(const bvec& uciCW, int nid, int rnti, int m_rb, cvec& out) {
  // 38.211 6.3.2.6: format 3 (non-interlaced) has no block-wise spreading (N_SF=1) and no
  // transform precoding; QPSK symbols are mapped directly onto M_RB*12 subcarriers.
  if (m_rb < 1) throw std::runtime_error("pucch3_sequence: m_rb must be >= 1");
  const int m_symb = m_rb * 12;
  if (static_cast<int>(uciCW.size()) != 2 * m_symb)
    throw std::runtime_error("pucch3_sequence: uciCW length must be 2*M_RB*12 for QPSK");

  bvec scr = uciCW;
  pucch34_scramble(scr, nid, rnti);
  out.resize(static_cast<std::size_t>(m_symb));
  qam_modulate(scr, m_symb, Qam::kQPSK, out.data());
}

void pucch4_sequence(const bvec& uciCW, int nid, int rnti, int sf, int occ_idx, cvec& out) {
  // 38.211 6.3.2.6: format 4 uses M_RB=1, N_SF in {2,4}. Scramble -> QPSK -> block-wise
  // spreading with OCC w_n -> transform precoding (DFT) over 12 subcarriers per symbol.
  if (sf != 2 && sf != 4) throw std::runtime_error("pucch4_sequence: sf must be 2 or 4");
  if (occ_idx < 0 || occ_idx >= sf) throw std::runtime_error("pucch4_sequence: occ_idx out of range");

  const int m_sc = 12;                       // M_RB=1 for format 4
  const int m_symb = m_sc;                   // QPSK symbols per block (12)
  if (static_cast<int>(uciCW.size()) != 2 * m_symb)
    throw std::runtime_error("pucch4_sequence: uciCW length must be 24 for QPSK (M_RB=1)");

  bvec scr = uciCW;
  pucch34_scramble(scr, nid, rnti);
  cvec d(static_cast<std::size_t>(m_symb));
  qam_modulate(scr, m_symb, Qam::kQPSK, d.data());

  // Block-wise spreading: y(l*m_sc + k) = w_n(k) * d((l*m_sc + k) mod (m_sc/sf)) with the OCC
  // applied along the subcarrier (frequency) direction per 6.3.2.6.3. For format 4 the OCC
  // spreads N_SF symbols in frequency: y spans sf*m_symb output samples (sf blocks of 12).
  std::vector<cf> w;
  pucch4_occ(sf, occ_idx, w);
  const int n_blocks = sf;
  cvec y(static_cast<std::size_t>(n_blocks * m_sc), cf(0, 0));
  // d has m_symb=12 symbols; each block l reuses d cyclically: y(l*12 + k) = w(k mod sf)... but
  // the spec spreads along frequency with w_n(floor(k/(M_sc/sf))). For M_RB=1, M_sc=12, sf=2:
  // w applied as w_n(k mod 2) to adjacent subcarriers of d before the DFT. We reproduce the
  // MATLAB nrPUCCH4 construction: block-wise spread then transform-precoded (DFT) per block.
  for (int l = 0; l < n_blocks; ++l)
    for (int k = 0; k < m_sc; ++k) {
      // spread: symbol d(l * (m_sc/sf) + (k mod (m_sc/sf))) weighted by w_n(k mod sf)
      const int d_idx = l * (m_sc / sf) + (k % (m_sc / sf));
      const int w_idx = k % sf;
      y[static_cast<std::size_t>(l * m_sc + k)] = d[static_cast<std::size_t>(d_idx)] * w[static_cast<std::size_t>(w_idx)];
    }

  // Transform precoding: DFT each 12-tap block (DFT-s-OFDM), and normalize.
  dsp::Fft fft(static_cast<std::size_t>(m_sc));
  out.resize(static_cast<std::size_t>(n_blocks * m_sc));
  for (int l = 0; l < n_blocks; ++l) {
    std::vector<cf> block(y.begin() + l * m_sc, y.begin() + (l + 1) * m_sc);
    fft.forward(block.data());
    const float norm = 1.0f / std::sqrt(static_cast<float>(m_sc));
    for (int k = 0; k < m_sc; ++k)
      out[static_cast<std::size_t>(l * m_sc + k)] = block[static_cast<std::size_t>(k)] * norm;
  }
}

}  // namespace phy::nr
