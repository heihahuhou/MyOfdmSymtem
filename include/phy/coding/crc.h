// phy/coding/crc.h
// Cyclic redundancy check. Generic MSB-first, non-reflected CRC engine implementing the
// 3GPP convention: the parity bits p0..p_{L-1} are the remainder of (message * D^L) / g(D),
// i.e. appending them makes the whole (message || crc) divisible by g(D).
//
// Polynomials (L-bit generator, leading D^L term implicit):
//   CRC24A g = D^24+D^23+D^18+D^17+D^14+D^11+D^10+D^7+D^6+D^5+D^4+D^3+D+1  (NR/LTE)
//   CRC24B g = D^24+D^23+D^6+D^5+D+1
//   CRC24C g = D^24+D^23+D^21+D^20+D^17+D^15+D^13+D^12+D^11+D^8+D^7+D^6+D^3+D+1
//   CRC16  g = D^16+D^12+D^5+1
//   CRC11  g = D^11+D^10+D^9+D^5+1
//   CRC6   g = D^6+D^5+1
//   CRC8   g = D^8+D^7+D^4+D^3+D+1  (LTE)
// The polynomial constants are to be cross-checked against 38.212/36.212 in the M2
// consistency step (the engine itself is validated by a self-consistency test).
#pragma once

#include <cstddef>
#include <cstdint>

#include "phy/common/types.h"

namespace phy::coding {

enum class CrcType { CRC24A, CRC24B, CRC24C, CRC16, CRC11, CRC6, CRC8 };

int crc_length(CrcType t);
std::uint32_t crc_generator(CrcType t);  // L-bit generator polynomial (leading 1 implicit)

// CRC over the first nbits of `bits` (MSB-first). Returns the L-bit remainder,
// MSB aligned to bit (L-1).
std::uint32_t crc_compute(const std::uint8_t* bits, std::size_t nbits, CrcType t);

// Append the CRC (p0..p_{L-1}) to a bit vector.
void crc_append(bvec& data, CrcType t);

// Verify that the trailing L bits are the CRC of the preceding bits.
bool crc_check(const bvec& data, CrcType t);

}  // namespace phy::coding
