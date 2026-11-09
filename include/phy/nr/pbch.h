// phy/nr/pbch.h
// NR PBCH / BCH processing (TS 38.212 7.1 for the transport channel, TS 38.211 7.3.3 for
// the physical channel and 7.4.1.4.1 for the PBCH DM-RS).
#pragma once

#include <cstdint>
#include <vector>

#include "phy/common/types.h"

namespace phy::nr {

// PBCH scrambling sequence (38.211 7.3.3.1): nrPRBS(ncellid, [v*n, n]).
void pbch_prbs(int ncellid, int v, int n, bvec& out);

// PBCH DM-RS: 144 QPSK symbols (38.211 7.4.1.4.1).
void pbch_dmrs(int ncellid, int ibar_ssb, cvec& out);

// Build the 32-bit BCH payload a (post table-7.1.1-1 interleaving and scrambling).
// Exposed separately so the interleaving/scrambling logic can be validated against MATLAB.
void bch_build_payload(const std::uint8_t* mib24, int sfn, int hrf, int Lssb, int idx_offset, int ncellid,
                       bvec& a32);

// Full BCH chain (38.212 7.1): 24-bit MIB -> 32-bit payload -> interleave -> scramble ->
// CRC24C -> Polar(56, E=864) -> rate match. Output is 864 bits.
void bch_encode(const std::uint8_t* mib24, int sfn, int hrf, int Lssb, int idx_offset, int ncellid,
                bvec& coded864);

// PBCH scrambling of the 864 coded bits (in place), 38.211 7.3.3.1.
void pbch_scramble(bvec& bits864, int ncellid, int v);

// Descramble PBCH LLRs (sign flip where the scrambling sequence is 1).
void pbch_descramble_llr(fvec& llr, int ncellid, int v);

// Decode: 864 LLRs -> CRC check -> 24-bit MIB (+ the 32-bit payload in aBar32).
// Returns false if the CRC24C check fails.
bool bch_decode(const float* llr864, int Lssb, int ncellid, bvec& aBar32, bvec& mib24);

}  // namespace phy::nr
