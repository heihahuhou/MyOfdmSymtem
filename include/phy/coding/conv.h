// phy/coding/conv.h
// LTE tail-biting convolutional code (TS 36.212 5.1.3.1) and Viterbi decoder.
// Constraint length 7, rate 1/3, polynomials G0=133, G1=171, G2=165 (octal).
// Output is block-wise [D0 D1 D2], total length 3*K.
#pragma once

#include <vector>

#include "phy/common/types.h"

namespace phy::coding {

// Tail-biting convolutional encode. Throws if K < 6.
void conv_encode(const std::uint8_t* d, int K, bvec& out);

// Soft-input Viterbi decode. llr_in holds the three streams' LLRs (length 3*K).
// Returns K hard-decided bits. (Tail-biting is approximated by a uniform initial-state
// prior, which is exact at high SNR; circular traceback can be added for very short K.)
void conv_decode(const float* llr_in, int K, bvec& out);

}  // namespace phy::coding
