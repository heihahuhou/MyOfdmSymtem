// phy/nr/uci.cpp
#include "phy/nr/uci.h"

#include <cmath>
#include <stdexcept>

#include "phy/coding/crc.h"
#include "phy/coding/polar.h"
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

}  // namespace

void uci_encode(const std::uint8_t* uci, int A, int Euci, bvec& out) {
  if (A < 12) throw std::runtime_error("uci_encode: only the Polar path (A >= 12) is implemented");
  if (A >= 360) throw std::runtime_error("uci_encode: segmentation (A >= 360) not implemented");

  const coding::CrcType ct = uci_crc_type(A);
  const int L = uci_crc_len(A);
  const int K = A + L;

  bvec bits(static_cast<std::size_t>(A));
  for (int i = 0; i < A; ++i) bits[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(uci[i] & 1);
  coding::crc_append(bits, ct);

  bvec mother;
  coding::polar_encode_mother(bits.data(), K, Euci, 10, false, mother);  // uplink: nMax=10, iIL=false

  bvec rm;
  coding::polar_rate_match(mother, K, Euci, rm);

  // coded-bit (triangular) interleaving, 38.212 5.4.1.3
  std::vector<int> perm;
  triangular_perm(Euci, perm);
  out.resize(static_cast<std::size_t>(Euci));
  for (int i = 0; i < Euci; ++i) out[static_cast<std::size_t>(i)] = rm[static_cast<std::size_t>(perm[static_cast<std::size_t>(i)])];
}

bool uci_decode(const float* llr, int Euci, int A, bvec& uci) {
  if (A < 12 || A >= 360) return false;
  std::vector<int> perm;
  triangular_perm(Euci, perm);
  // de-interleave: recovered[perm[i]] = llr[i]
  std::vector<float> de(static_cast<std::size_t>(Euci));
  for (int i = 0; i < Euci; ++i) de[static_cast<std::size_t>(perm[static_cast<std::size_t>(i)])] = llr[i];

  const coding::CrcType ct = uci_crc_type(A);
  const int L = uci_crc_len(A);
  const int K = A + L;

  bvec dec;
  coding::polar_decode_sc(de.data(), K, Euci, 10, false, dec);
  if (!coding::crc_check(dec, ct)) return false;
  uci.assign(dec.begin(), dec.begin() + A);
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

}  // namespace phy::nr
