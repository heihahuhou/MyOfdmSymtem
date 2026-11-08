// phy/coding/turbo.h
// LTE Turbo codec (TS 36.212 5.1.3.2): rate-1/3 parallel concatenated convolutional
// code with two 8-state RSC constituent encoders, QPP interleaver, trellis termination,
// and an iterative max-log-MAP (BCJR) decoder.
#pragma once

#include <vector>

#include "phy/common/types.h"

namespace phy::coding {

// Block-wise output [S P1 P2], total length 3*(K+4). Throws if K is not a legal size.
void turbo_encode(const std::uint8_t* d, int K, bvec& out);

// Iterative max-log-MAP decoder. Inputs are the three streams' LLRs, each of length K+4
// (tail LLRs included; they are used for trellis termination). llr_out has length K.
void turbo_decode(const float* llr_sys, const float* llr_p1, const float* llr_p2, int K, int iterations,
                  fvec& llr_out);

// Decode to hard bits.
void turbo_decode_bits(const float* llr_sys, const float* llr_p1, const float* llr_p2, int K, int iterations,
                       bvec& out);

}  // namespace phy::coding
