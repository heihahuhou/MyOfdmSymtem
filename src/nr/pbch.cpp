// phy/nr/pbch.cpp
#include "phy/nr/pbch.h"

#include <array>
#include <stdexcept>

#include "phy/coding/crc.h"
#include "phy/coding/polar.h"
#include "phy/nr/modulation.h"
#include "phy/nr/sequence.h"

namespace phy::nr {

namespace {

constexpr int kA = 32;      // BCH payload length
constexpr int kPolarK = 56; // payload + CRC24C
constexpr int kPolarE = 864;

// TS 38.212 Table 7.1.1-1 (0-based)
constexpr std::array<int, 32> kBchG = {16, 23, 18, 17, 8,  30, 10, 6,  24, 7,  0,  5,  3,  2,  1,  4,
                                       9,  11, 12, 13, 14, 15, 19, 20, 21, 22, 25, 26, 27, 28, 29, 31};

struct BchMap {
  std::array<int, kA> idx_to_pos{};          // aBar index -> a position
  std::array<bool, kA> scrambled{};          // per a position
};

BchMap bch_mapping(int Lssb) {
  BchMap m;
  m.scrambled.fill(true);
  int jSFN = 0, jHRF = 10, jSSB = 11, jOTH = 14;
  for (int idx = 0; idx < kA; ++idx) {
    if ((idx >= 1 && idx <= 6) || (idx >= 24 && idx <= 27)) {
      const int pos = kBchG[static_cast<std::size_t>(jSFN)];
      m.idx_to_pos[static_cast<std::size_t>(idx)] = pos;
      if (idx == 25 || idx == 26) m.scrambled[static_cast<std::size_t>(pos)] = false;
      ++jSFN;
    } else if (idx == 28) {
      const int pos = kBchG[static_cast<std::size_t>(jHRF)];
      m.idx_to_pos[static_cast<std::size_t>(idx)] = pos;
      m.scrambled[static_cast<std::size_t>(pos)] = false;
    } else if (idx >= 29 && idx <= 31) {
      const int pos = kBchG[static_cast<std::size_t>(jSSB)];
      m.idx_to_pos[static_cast<std::size_t>(idx)] = pos;
      if (Lssb == 64) m.scrambled[static_cast<std::size_t>(pos)] = false;
      ++jSSB;
    } else {
      m.idx_to_pos[static_cast<std::size_t>(idx)] = kBchG[static_cast<std::size_t>(jOTH)];
      ++jOTH;
    }
  }
  return m;
}

int bch_M(int Lssb) { return (Lssb == 64) ? kA - 6 : kA - 3; }

}  // namespace

void pbch_prbs(int ncellid, int v, int n, bvec& out) {
  GoldSequence g(static_cast<std::uint32_t>(ncellid));
  g.advance(static_cast<std::size_t>(v) * static_cast<std::size_t>(n));
  out.resize(static_cast<std::size_t>(n));
  g.generate(out.data(), static_cast<std::size_t>(n));
}

void pbch_dmrs(int ncellid, int ibar_ssb, cvec& out) {
  const std::uint32_t cinit = (1u << 11) * static_cast<std::uint32_t>(ibar_ssb + 1) *
                                  static_cast<std::uint32_t>(ncellid / 4 + 1) +
                              (1u << 6) * static_cast<std::uint32_t>(ibar_ssb + 1) +
                              static_cast<std::uint32_t>(ncellid % 4);
  GoldSequence g(cinit);
  bvec prbs(288);
  g.generate(prbs.data(), 288);
  out.resize(144);
  qam_modulate(prbs, 144, Qam::kQPSK, out.data());
}

void bch_build_payload(const std::uint8_t* mib24, int sfn, int hrf, int Lssb, int idx_offset, int ncellid,
                       bvec& a32) {
  // payload aBar (32 bits)
  bvec aBar(kA, 0);
  for (int i = 0; i < 24; ++i) aBar[static_cast<std::size_t>(i)] = mib24[i];
  const int sfn16 = ((sfn % 16) + 16) % 16;
  for (int b = 0; b < 4; ++b) aBar[static_cast<std::size_t>(24 + b)] = static_cast<std::uint8_t>((sfn16 >> (3 - b)) & 1);
  aBar[28] = static_cast<std::uint8_t>(hrf & 1);
  if (Lssb == 64) {
    const int x = idx_offset / 8;
    for (int b = 0; b < 3; ++b) aBar[static_cast<std::size_t>(29 + b)] = static_cast<std::uint8_t>((x >> (2 - b)) & 1);
  } else {
    aBar[29] = static_cast<std::uint8_t>((idx_offset / 16) & 1);
    aBar[30] = 0;
    aBar[31] = 0;
  }

  const BchMap m = bch_mapping(Lssb);

  // interleave
  bvec a(kA, 0);
  for (int idx = 0; idx < kA; ++idx)
    a[static_cast<std::size_t>(m.idx_to_pos[static_cast<std::size_t>(idx)])] = aBar[static_cast<std::size_t>(idx)];

  // scramble (v = aBar[25]*2 + aBar[26], MSB first)
  const int v = (aBar[25] << 1) | aBar[26];
  bvec seqM;
  pbch_prbs(ncellid, v, bch_M(Lssb), seqM);
  bvec seqFull(kA, 0);
  std::size_t si = 0;
  for (int i = 0; i < kA; ++i)
    if (m.scrambled[static_cast<std::size_t>(i)]) seqFull[static_cast<std::size_t>(i)] = seqM[si++];
  for (int i = 0; i < kA; ++i) a[static_cast<std::size_t>(i)] ^= seqFull[static_cast<std::size_t>(i)];

  a32 = std::move(a);
}

void bch_encode(const std::uint8_t* mib24, int sfn, int hrf, int Lssb, int idx_offset, int ncellid,
                bvec& coded864) {
  bvec a;
  bch_build_payload(mib24, sfn, hrf, Lssb, idx_offset, ncellid, a);

  // CRC24C + Polar + rate matching
  bvec msgcrc = a;
  coding::crc_append(msgcrc, coding::CrcType::CRC24C);
  bvec mother;
  coding::polar_encode_mother(msgcrc.data(), kPolarK, kPolarE, 9, true, mother);
  coding::polar_rate_match(mother, kPolarK, kPolarE, coded864);
}

void pbch_scramble(bvec& bits864, int ncellid, int v) {
  bvec seq;
  pbch_prbs(ncellid, v, static_cast<int>(bits864.size()), seq);
  for (std::size_t i = 0; i < bits864.size(); ++i) bits864[i] ^= seq[i];
}

void pbch_descramble_llr(fvec& llr, int ncellid, int v) {
  bvec seq;
  pbch_prbs(ncellid, v, static_cast<int>(llr.size()), seq);
  for (std::size_t i = 0; i < llr.size(); ++i)
    if (seq[i]) llr[i] = -llr[i];
}

bool bch_decode(const float* llr864, int Lssb, int ncellid, bvec& aBar32, bvec& mib24) {
  bvec dec56;
  coding::polar_decode_sc(llr864, kPolarK, kPolarE, 9, true, dec56);
  if (!coding::crc_check(dec56, coding::CrcType::CRC24C)) return false;

  bvec a(dec56.begin(), dec56.begin() + kA);
  const BchMap m = bch_mapping(Lssb);

  // v is carried in unscrambled positions (payload idx 25/26)
  const int pos25 = m.idx_to_pos[25];
  const int pos26 = m.idx_to_pos[26];
  const int v = (a[static_cast<std::size_t>(pos25)] << 1) | a[static_cast<std::size_t>(pos26)];

  bvec seqM;
  pbch_prbs(ncellid, v, bch_M(Lssb), seqM);
  bvec seqFull(kA, 0);
  std::size_t si = 0;
  for (int i = 0; i < kA; ++i)
    if (m.scrambled[static_cast<std::size_t>(i)]) seqFull[static_cast<std::size_t>(i)] = seqM[si++];
  for (int i = 0; i < kA; ++i) a[static_cast<std::size_t>(i)] ^= seqFull[static_cast<std::size_t>(i)];

  aBar32.resize(kA);
  for (int idx = 0; idx < kA; ++idx) aBar32[static_cast<std::size_t>(idx)] = a[static_cast<std::size_t>(m.idx_to_pos[static_cast<std::size_t>(idx)])];
  mib24.assign(aBar32.begin(), aBar32.begin() + 24);
  return true;
}

}  // namespace phy::nr
