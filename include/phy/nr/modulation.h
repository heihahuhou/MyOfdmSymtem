// phy/nr/modulation.h
// Digital modulation / demodulation and LLR computation.
// Spec: TS 38.211 5.1.2 (scrambling), 5.1.3 (modulation mapping); TS 38.211 Table 5.1.3-1.
//
// [IMPORTANT] The bit-to-I/Q ordering (bit_order):
//   kInterleaved: even bits -> I, odd bits -> Q  (3GPP TS 38.211 5.1, DEFAULT)
//   kBlockI     : first half of the bits -> I, second half -> Q (srsRAN style)
// The 3GPP mapping is interleaved: for 16QAM b(4i),b(4i+1) -> I and b(4i+2),b(4i+3) -> Q;
// equivalently even-position bits -> I, odd-position bits -> Q (with the first even bit the
// I sign, the first odd bit the Q sign). kBlockI is a legacy alias kept for srsRAN parity.
// Both give the same constellation/Gray/BER; only the bit ordering differs. kInterleaved is
// the standard order and is now locked by a standard-vector test (qam_matches_38_211_table).
#pragma once

#include <cstddef>
#include <string>

#include "phy/common/types.h"

namespace phy::nr {

enum class Qam { kQPSK = 2, kQAM16 = 4, kQAM64 = 6, kQAM256 = 8 };

enum class BitOrder { kBlockI = 0, kInterleaved = 1 };

inline int qam_bits(Qam q) { return static_cast<int>(q); }
inline int qam_order(Qam q) { return 1 << static_cast<int>(q); }

Qam qam_from_string(const std::string& s);   // "qpsk"/"16qam"/"64qam"/"256qam"; throws on unknown
const char* qam_to_string(Qam q);

// Constellation normalization factor (so that E[|s|^2] = 1)
float qam_norm(Qam q);

// Modulate: bits must be at least n_sym * qam_bits(q)
void qam_modulate(const bvec& bits, std::size_t n_sym, Qam q, cf* out, BitOrder order = BitOrder::kInterleaved);

// Demodulate: max-log LLR, llr = ln(P(b=0)/P(b=1)) > 0 means bit 0.
// noise_var is the total complex noise variance E[|n|^2] on this RE.
void qam_llr(const cf* in, std::size_t n_sym, Qam q, float noise_var, float* llr,
             BitOrder order = BitOrder::kInterleaved);

// Hard decision: LLR -> bit
inline std::uint8_t llr_hard(float l) { return l > 0.f ? 0u : 1u; }

}  // namespace phy::nr
