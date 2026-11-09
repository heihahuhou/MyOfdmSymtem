// phy/nr/sequence.h
// Gold sequence and scrambling per TS 38.211 5.2.1 (dual x1/x2 LFSRs, Nc = 1600).
// This is the common primitive for all NR channels: scrambling, QPSK reference signals,
// low-PAPR DMRS sequences, PUCCH, etc.
#pragma once

#include <cstdint>

#include "phy/common/types.h"

namespace phy::nr {

class GoldSequence {
 public:
  explicit GoldSequence(std::uint32_t c_init) { reset(c_init); }

  void reset(std::uint32_t c_init);
  std::uint8_t next();  // single output bit c(n)
  void generate(std::uint8_t* out, std::size_t n);
  void advance(std::size_t n);  // skip n output bits (subsequence extraction)

 private:
  static constexpr std::uint32_t kMask31 = (1u << 31) - 1u;
  std::uint32_t x1_{1u};
  std::uint32_t x2_{0u};
};

// Bit-level scrambling: b(i) ^= c(i); the c_init is computed by the caller per spec.
void nr_scramble(bvec& bits, std::uint32_t c_init);

// c_init composition per 38.211 (each channel passes n_RNTI / q / n_ID per its formula)
inline std::uint32_t c_init_rnti(std::uint32_t n_rnti, std::uint32_t q, std::uint32_t n_id) {
  return (n_rnti << 15) | (q << 14) | (n_id & 0x3FFFu);
}

// Zadoff-Chu sequence (PRACH / PUCCH format 1), per TS 38.211 5.2.2:
//   x_u(i) = exp(-j*pi*u*i*(i+1)/N)   (N odd)
//   x_u(i) = exp(-j*pi*u*i*i/N)       (N even)
//   x_{u,cv}(n) = x_u((n + cv) mod N)
void zc_sequence(int n_zc, int u, int cv, cvec& out);

}  // namespace phy::nr
