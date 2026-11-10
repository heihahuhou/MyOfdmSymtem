// phy/lte/ctrl.cpp
#include "phy/lte/ctrl.h"

#include <cmath>
#include <stdexcept>

#include "phy/coding/conv.h"
#include "phy/coding/crc.h"
#include "phy/coding/lte_segment.h"
#include "phy/nr/modulation.h"
#include "phy/nr/sequence.h"

namespace phy::lte {

namespace {

// TS 36.212 Table 5.3.4-1: 32-bit <b0..b31> codewords for CFI = 1, 2, 3.
constexpr std::uint8_t kPcfichCw[3][32] = {
    {0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1},
    {1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0},
    {1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1}};

}  // namespace

const std::uint8_t* lte_pcfich_codeword(int cfi) {
  if (cfi < 1 || cfi > 3) throw std::runtime_error("lte_pcfich_codeword: CFI must be 1..3");
  return kPcfichCw[cfi - 1];
}

void lte_dci_encode(const std::uint8_t* dci, int K, int rnti, int outlen, bvec& out) {
  if (K <= 0) throw std::runtime_error("lte_dci_encode: empty DCI");

  // CRC16 attachment with the RNTI masking the parity bits MSB first (36.212 5.3.3.2)
  bvec bits(static_cast<std::size_t>(K));
  for (int i = 0; i < K; ++i) bits[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(dci[i] & 1);
  coding::crc_append(bits, coding::CrcType::CRC16);
  for (int i = 0; i < 16; ++i)
    bits[static_cast<std::size_t>(K + i)] ^= static_cast<std::uint8_t>((rnti >> (15 - i)) & 1);

  // tail-biting rate-1/3 convolutional coding, then rate matching
  bvec d3;
  coding::conv_encode(bits.data(), K + 16, d3);
  coding::lte_rate_match_conv(std::vector<std::int8_t>(d3.begin(), d3.end()), outlen, out);
}

bool lte_dci_decode(const float* llr, int outlen, int rnti, int K, bvec& dci) {
  const int Ktot = K + 16;
  std::vector<float> d3llr;
  coding::lte_rate_recover_conv(llr, outlen, Ktot, d3llr);

  // conv_decode expects the three streams concatenated (length 3*Ktot)
  bvec dec;
  coding::conv_decode(d3llr.data(), Ktot, dec);

  // unmask the CRC and check
  bvec payload(dec.begin(), dec.begin() + Ktot);
  for (int i = 0; i < 16; ++i)
    payload[static_cast<std::size_t>(K + i)] ^= static_cast<std::uint8_t>((rnti >> (15 - i)) & 1);
  if (!coding::crc_check(payload, coding::CrcType::CRC16)) return false;
  dci.assign(payload.begin(), payload.begin() + K);
  return true;
}

std::uint16_t lte_bch_crc_mask(int n_ports) {
  // TS 36.212 5.3.1.1: the PBCH CRC16 is XORed with an antenna-configuration-dependent
  // 16-bit sequence so that the UE can blind-detect the number of CRS ports.
  switch (n_ports) {
    case 1: return 0x0000u;
    case 2: return 0xFFFFu;
    case 4: return 0x5555u;
    default: throw std::runtime_error("lte_bch_crc_mask: n_ports must be 1, 2 or 4");
  }
}

void lte_bch_encode(const std::uint8_t* mib24, int n_ports, bvec& out1920) {
  const std::uint16_t mask = lte_bch_crc_mask(n_ports);

  bvec bits(24);
  for (int i = 0; i < 24; ++i) bits[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(mib24[i] & 1);
  coding::crc_append(bits, coding::CrcType::CRC16);
  for (int i = 0; i < 16; ++i)
    bits[static_cast<std::size_t>(24 + i)] ^= static_cast<std::uint8_t>((mask >> (15 - i)) & 1);

  bvec d3;
  coding::conv_encode(bits.data(), 40, d3);  // 120 bits
  coding::lte_rate_match_conv(std::vector<std::int8_t>(d3.begin(), d3.end()), 1920, out1920);
}

bool lte_bch_decode(const float* llr1920, int n_ports, bvec& mib24) {
  const std::uint16_t mask = lte_bch_crc_mask(n_ports);
  std::vector<float> d3llr;
  coding::lte_rate_recover_conv(llr1920, 1920, 40, d3llr);
  bvec dec;
  coding::conv_decode(d3llr.data(), 40, dec);

  bvec payload(dec.begin(), dec.begin() + 40);
  for (int i = 0; i < 16; ++i)
    payload[static_cast<std::size_t>(24 + i)] ^= static_cast<std::uint8_t>((mask >> (15 - i)) & 1);
  if (!coding::crc_check(payload, coding::CrcType::CRC16)) return false;
  mib24.assign(payload.begin(), payload.begin() + 24);
  return true;
}

void lte_pbch_indices(int n_rb, int n_cell_id, bool extended_cp, std::vector<int>& re,
                      std::vector<int>& ks, std::vector<int>& ls) {
  const int n_sc = 12 * n_rb;
  const int centre = n_sc / 2;
  const int half = 36;  // 72 subcarriers = 6 RB
  const int vShift = n_cell_id % 6;

  // PBCH symbols within the subframe (slot 1 of subframe 0)
  std::vector<int> pbchSym;
  if (extended_cp) pbchSym = {6, 7, 8, 9};
  else pbchSym = {7, 8, 9, 10};

  // CRS-bearing symbols for 4 antenna ports (ports 0/1: l = 0,4 per slot; ports 2/3: l = 1)
  const int slotSyms = extended_cp ? 6 : 7;
  const std::vector<int> crsInSlot = extended_cp ? std::vector<int>{0, 1, 3, 4} : std::vector<int>{0, 1, 4};

  re.clear(); ks.clear(); ls.clear();
  for (int l : pbchSym) {
    const int lInSlot = l % slotSyms;
    bool hasCrs = false;
    for (int c : crsInSlot)
      if (c == lInSlot) hasCrs = true;

    for (int k = centre - half; k < centre + half; ++k) {
      if (k < 0 || k >= n_sc) continue;
      // In a 4-port CRS symbol the excluded subcarriers are k = 6m+v and 6m+v+3, i.e. every
      // third subcarrier starting at v.
      if (hasCrs && ((k - vShift) % 3 == 0)) continue;
      re.push_back(l * n_sc + k);
      ks.push_back(k);
      ls.push_back(l);
    }
  }
}

void lte_phich(int n_group, int n_seq, int hi, int n_cell_id, int ns, cvec& symbols) {
  // The 12 PHICH symbols depend only on (n_seq, hi, N_ID, n_s): the GROUP INDEX does NOT
  // change them, it only selects which 3 REGs carry them. Verified against ltePHICH at
  // 50 RB (2 groups): group 0's and group 1's symbol blocks are identical for the same
  // (n_seq, hi). Earlier "group 1 doesn't match" was an artefact of testing at 25 RB, where
  // ltePHICHInfo reports NGroups = 1 so group 1 does not exist.
  (void)n_group;
  if (n_seq < 0 || n_seq > 3) throw std::runtime_error("lte_phich: n_seq must be 0..3");

  // TS 36.211 6.9.3 orthogonal sequences (length 4, normal CP), indexed by n_orth
  static const int kW[4][4] = {{1, 1, 1, 1}, {1, -1, 1, -1}, {1, 1, -1, -1}, {1, -1, -1, 1}};
  const int nOrth = n_seq % 4;

  // 3 repetitions of the HI bit, then scrambling (36.211 6.9.1)
  const std::uint32_t cinit =
      ((static_cast<std::uint32_t>(ns / 2) + 1u) * (2u * static_cast<std::uint32_t>(n_cell_id) + 1u) * 512u +
       static_cast<std::uint32_t>(n_cell_id)) &
      ((1u << 31) - 1u);
  nr::GoldSequence g(cinit);
  std::uint8_t c[12];
  g.generate(c, 12);

  const double k = 1.0 / std::sqrt(2.0);
  symbols.resize(12);
  for (int i = 0; i < 12; ++i) {
    const int bit = (hi & 1) ^ c[i];
    const int sign = (1 - 2 * bit) * kW[nOrth][i % 4];
    const float v = static_cast<float>(sign * k);
    symbols[static_cast<std::size_t>(i)] = cf(v, v);  // BPSK: (1+j)/sqrt(2) scaled by sign
  }
}

void lte_pdcch_scramble(bvec& bits, int n_cell_id, int ns) {
  const std::uint32_t cinit =
      (static_cast<std::uint32_t>(ns / 2) * 512u + static_cast<std::uint32_t>(n_cell_id)) & ((1u << 31) - 1u);
  nr::GoldSequence g(cinit);
  for (auto& b : bits) b ^= g.next();
}

void lte_pdcch_descramble_llr(fvec& llr, int n_cell_id, int ns) {
  const std::uint32_t cinit =
      (static_cast<std::uint32_t>(ns / 2) * 512u + static_cast<std::uint32_t>(n_cell_id)) & ((1u << 31) - 1u);
  nr::GoldSequence g(cinit);
  for (std::size_t i = 0; i < llr.size(); ++i)
    if (g.next()) llr[i] = -llr[i];
}

void lte_pcfich(int cfi, int n_cell_id, int ns, cvec& symbols) {
  const std::uint8_t* cw = lte_pcfich_codeword(cfi);
  bvec bits(cw, cw + 32);

  // TS 36.211 6.7.1: c_init = (floor(n_s/2) + 1) * (2*N_ID + 1) * 2^9 + N_ID
  // (note this differs from the PDCCH scrambling initialization)
  const std::uint32_t cinit =
      ((static_cast<std::uint32_t>(ns / 2) + 1u) * (2u * static_cast<std::uint32_t>(n_cell_id) + 1u) * 512u +
       static_cast<std::uint32_t>(n_cell_id)) &
      ((1u << 31) - 1u);
  nr::GoldSequence g(cinit);
  for (auto& b : bits) b ^= g.next();

  symbols.resize(16);
  nr::qam_modulate(bits, 16, nr::Qam::kQPSK, symbols.data());
}

}  // namespace phy::lte
