// phy/nr/pdcch.cpp
#include "phy/nr/pdcch.h"

#include <stdexcept>

#include "phy/coding/crc.h"
#include "phy/coding/polar.h"
#include "phy/nr/modulation.h"
#include "phy/nr/sequence.h"

namespace phy::nr {

std::uint32_t dci_crc(const std::uint8_t* dci, int Kin, int rnti) {
  // CRC24C over [1 x 24, dci] then XOR with the RNTI (low 16 bits), per the 5G Toolbox
  // nrDCIEncode construction.
  bvec padded;
  padded.reserve(static_cast<std::size_t>(24 + Kin));
  for (int i = 0; i < 24; ++i) padded.push_back(1);
  for (int i = 0; i < Kin; ++i) padded.push_back(static_cast<std::uint8_t>(dci[i] & 1));

  const std::uint32_t crc = coding::crc_compute(padded.data(), padded.size(), coding::CrcType::CRC24C);
  return (crc ^ static_cast<std::uint32_t>(rnti & 0xFFFF)) & 0xFFFFFFu;
}

void dci_encode(const std::uint8_t* dci, int Kin, int rnti, int E, bvec& out) {
  if (Kin < 12 || Kin > 140) throw std::runtime_error("dci_encode: DCI length must be 12..140");
  const int K = Kin + 24;

  bvec cVec(static_cast<std::size_t>(K), 0);
  for (int i = 0; i < Kin; ++i) cVec[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(dci[i] & 1);
  const std::uint32_t crc = dci_crc(dci, Kin, rnti);
  for (int j = 0; j < 24; ++j)
    cVec[static_cast<std::size_t>(Kin + j)] = static_cast<std::uint8_t>((crc >> (23 - j)) & 1u);

  bvec mother;
  coding::polar_encode_mother(cVec.data(), K, E, 9, true, mother);
  coding::polar_rate_match(mother, K, E, out);
}

bool dci_decode(const float* llr, int E, int rnti, int Kin, bvec& dci) {
  const int K = Kin + 24;
  bvec dec;
  coding::polar_decode_sc(llr, K, E, 9, true, dec);

  bvec dciBits(dec.begin(), dec.begin() + Kin);
  std::uint32_t crcRx = 0;
  for (int j = 0; j < 24; ++j) crcRx |= static_cast<std::uint32_t>(dec[static_cast<std::size_t>(Kin + j)]) << (23 - j);

  const std::uint32_t crcCalc = dci_crc(dciBits.data(), Kin, rnti);
  if (crcCalc != (crcRx & 0xFFFFFFu)) return false;
  dci = std::move(dciBits);
  return true;
}

void pdcch_scramble(bvec& bits, int nid, int nrnti) {
  const std::uint32_t cinit =
      (static_cast<std::uint32_t>(nrnti) * 65536u + static_cast<std::uint32_t>(nid)) & 0x7FFFFFFFu;
  GoldSequence g(cinit);
  for (auto& b : bits) b ^= g.next();
}

void pdcch_descramble_llr(fvec& llr, int nid, int nrnti) {
  const std::uint32_t cinit =
      (static_cast<std::uint32_t>(nrnti) * 65536u + static_cast<std::uint32_t>(nid)) & 0x7FFFFFFFu;
  GoldSequence g(cinit);
  for (std::size_t i = 0; i < llr.size(); ++i)
    if (g.next()) llr[i] = -llr[i];
}

void pdcch_re_indices(int n_rb, int duration, int al, int cce_start, std::vector<int>& data_idx,
                      std::vector<int>& dmrs_idx, bool interleaved, int L, int R, int n_shift) {
  static const int kDataSc[9] = {0, 2, 3, 4, 6, 7, 8, 10, 11};
  static const int kDmrsSc[3] = {1, 5, 9};
  const int n_sc = 12 * n_rb;
  const int n_reg = n_rb * duration;  // N_REG^CORESET
  data_idx.clear();
  dmrs_idx.clear();
  data_idx.reserve(static_cast<std::size_t>(al) * 54);
  dmrs_idx.reserve(static_cast<std::size_t>(al) * 18);

  // Non-interleaved: L = 6, f(x) = x (CCE j occupies REGs 6j .. 6j+5 contiguously).
  const int bundle_size = interleaved ? L : 6;
  const int n_bundles = n_reg / bundle_size;  // N_REG^CORESET / L

  const int regs_per_cce = 6;                 // 1 CCE = 6 REGs
  const int bundles_per_cce = regs_per_cce / bundle_size;  // 6/L

  // Precompute the interleaver f(x) for x in [0, n_bundles) when interleaved.
  std::vector<int> f;
  if (interleaved) {
    if (n_reg % bundle_size != 0)
      throw std::runtime_error("pdcch_re_indices: N_REG_CORESET must be a multiple of the bundle size");
    // C = N_REG^CORESET / (L * R); must be integer (UE is not expected to handle otherwise).
    if (n_bundles % R != 0)
      throw std::runtime_error("pdcch_re_indices: interleaver C = N_REG/(L*R) is not an integer");
    const int C = n_bundles / R;
    f.resize(static_cast<std::size_t>(n_bundles));
    for (int x = 0; x < n_bundles; ++x) {
      const int c = x / R;   // x = c*R + r
      const int r = x % R;
      int idx = (r * C + c + n_shift) % n_bundles;
      if (idx < 0) idx += n_bundles;
      f[static_cast<std::size_t>(x)] = idx;
    }
  }

  for (int c = 0; c < al; ++c) {
    const int cce = cce_start + c;
    for (int b = 0; b < bundles_per_cce; ++b) {
      // bundle index within this CCE's span: 6j/L + b, mapped through f (or identity)
      const int x = cce * bundles_per_cce + b;
      const int bundle = interleaved ? f[static_cast<std::size_t>(x)] : x;
      for (int e = 0; e < bundle_size; ++e) {
        const int reg = bundle * bundle_size + e;  // time-first REG index
        const int sym = reg / n_rb;
        const int rb = reg % n_rb;
        if (sym >= duration) throw std::runtime_error("pdcch_re_indices: aggregation exceeds CORESET");
        for (int i = 0; i < 9; ++i) data_idx.push_back(sym * n_sc + rb * 12 + kDataSc[i]);
        for (int i = 0; i < 3; ++i) dmrs_idx.push_back(sym * n_sc + rb * 12 + kDmrsSc[i]);
      }
    }
  }
}

void pdcch_dmrs_symbol(int n_id, int l, int n_sf, cvec& out) {
  // 38.211 7.4.1.3.1: c_init = (2^17 * (N_symb^slot * n_sf + l + 1) * (2*N_ID + 1) + 2*N_ID) mod 2^31.
  constexpr std::uint32_t kN_symb_slot = 14;  // normal CP
  const std::uint32_t frame_term =
      kN_symb_slot * static_cast<std::uint32_t>(n_sf) + static_cast<std::uint32_t>(l) + 1u;
  const std::uint32_t n_id_u = static_cast<std::uint32_t>(n_id) & 0xFFFFu;
  const std::uint32_t cinit = ((frame_term * (2u * n_id_u + 1u)) << 17) + (2u * n_id_u);
  GoldSequence g(cinit & 0x7FFFFFFFu);
  bvec bits(6);
  g.generate(bits.data(), 6);
  out.resize(3);
  qam_modulate(bits, 3, Qam::kQPSK, out.data());
}

void pdcch_dmrs(int n_id, int al, cvec& out, int n_rb, int n_sf, int l0) {
  // Time-first REG ordering (see pdcch_re_indices): REG index -> symbol = reg / n_rb. Each REG
  // contributes 3 DM-RS REs whose values are r_l(0..2) for that REG's OFDM symbol l = l0 + sym.
  // The CCEs occupy AL*6 consecutive REGs (non-interleaved) or interleaved REGs; the symbol of
  // each REG still follows sym = reg/n_rb in both cases, so we iterate REGs 0..AL*6-1 in the
  // same order pdcch_re_indices emits them (time-first within each CCE bundle is preserved by
  // the bundle mapping: bundle index -> contiguous REGs).
  const int n_reg_total = al * 6;
  out.resize(static_cast<std::size_t>(n_reg_total) * 3);

  // Precompute one r_l per CORESET symbol used (at most n_sym = ceil(AL*6/n_rb) symbols).
  std::vector<cvec> seq_per_sym;
  const int n_sym = (n_reg_total + n_rb - 1) / n_rb;
  seq_per_sym.resize(static_cast<std::size_t>(n_sym));
  for (int s = 0; s < n_sym; ++s) pdcch_dmrs_symbol(n_id, l0 + s, n_sf, seq_per_sym[static_cast<std::size_t>(s)]);

  for (int reg = 0; reg < n_reg_total; ++reg) {
    const int sym = reg / n_rb;
    const cvec& r = seq_per_sym[static_cast<std::size_t>(sym)];
    out[static_cast<std::size_t>(reg) * 3 + 0] = r[0];
    out[static_cast<std::size_t>(reg) * 3 + 1] = r[1];
    out[static_cast<std::size_t>(reg) * 3 + 2] = r[2];
  }
}

}  // namespace phy::nr
