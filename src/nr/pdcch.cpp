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
                      std::vector<int>& dmrs_idx) {
  static const int kDataSc[9] = {0, 2, 3, 4, 6, 7, 8, 10, 11};
  static const int kDmrsSc[3] = {1, 5, 9};
  const int n_sc = 12 * n_rb;
  data_idx.clear();
  dmrs_idx.clear();
  data_idx.reserve(static_cast<std::size_t>(al) * 54);
  dmrs_idx.reserve(static_cast<std::size_t>(al) * 18);
  for (int c = 0; c < al; ++c) {
    const int cce = cce_start + c;
    for (int r = 0; r < 6; ++r) {
      const int reg = cce * 6 + r;      // time-first REG index
      const int sym = reg / n_rb;
      const int rb = reg % n_rb;
      if (sym >= duration) throw std::runtime_error("pdcch_re_indices: aggregation exceeds CORESET");
      for (int i = 0; i < 9; ++i) data_idx.push_back(sym * n_sc + rb * 12 + kDataSc[i]);
      for (int i = 0; i < 3; ++i) dmrs_idx.push_back(sym * n_sc + rb * 12 + kDmrsSc[i]);
    }
  }
}

void pdcch_dmrs(int ncellid, int n_rnti, int al, cvec& out) {
  // Simplified DM-RS: QPSK from a Gold sequence keyed by the cell ID / RNTI. Both ends use
  // the same generator so it serves for LS channel estimation; the exact 38.211 7.4.1.3.2
  // c_init is a refinement.
  const std::uint32_t cinit =
      ((static_cast<std::uint32_t>(ncellid) << 8) ^ (static_cast<std::uint32_t>(n_rnti) & 0xFFu)) & 0x7FFFFFFFu;
  GoldSequence g(cinit);
  const std::size_t n = static_cast<std::size_t>(al) * 18;
  bvec bits(2 * n);
  g.generate(bits.data(), bits.size());
  out.resize(n);
  qam_modulate(bits, n, Qam::kQPSK, out.data());
}

}  // namespace phy::nr
