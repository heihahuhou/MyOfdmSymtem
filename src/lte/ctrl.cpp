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
