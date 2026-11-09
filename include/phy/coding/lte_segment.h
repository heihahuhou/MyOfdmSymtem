// phy/coding/lte_segment.h
// LTE code block segmentation (TS 36.212 5.1.2) and turbo/convolutional rate matching
// (TS 36.212 5.1.4). Code blocks use -1 to mark <NULL> filler bits, matching the MATLAB
// convention.
#pragma once

#include <cstdint>
#include <vector>

#include "phy/common/types.h"

namespace phy::coding {

struct LteSegInfo {
  int B = 0;        // input block length
  int C = 1;        // number of code blocks
  int K_plus = 0;   // larger code block size
  int K_minus = 0;  // smaller code block size
  int C_plus = 0;   // number of K_plus blocks
  int C_minus = 0;  // number of K_minus blocks
  int F = 0;        // number of filler bits
  bool segmented = false;  // true when a CRC24B is appended per block
};

LteSegInfo lte_seg_info(int B);

// Segment a transport block. Each output block has length K (K_plus or K_minus), with the
// CRC24B appended when segmentation occurs and the <NULL> fillers (-1) prepended.
void lte_segment(const bvec& blk, std::vector<std::vector<int8_t>>& blocks);

// Inverse: concatenate code blocks (dropping fillers) and verify the per-block CRC24B.
bool lte_desegment(const std::vector<std::vector<int8_t>>& blocks, bvec& blk);

// Turbo rate matching (36.212 5.1.4.1): input is the concatenated [d0 d1 d2] (3 equal
// sub-blocks of K_pi bits), output length E, redundancy version rv.
void lte_rate_match_turbo(const std::vector<int8_t>& d3, int E, int rv, bvec& out);

// Convolutional rate matching (36.212 5.1.4.2).
void lte_rate_match_conv(const std::vector<int8_t>& d3, int E, bvec& out);

// Inverse of lte_rate_match_turbo: scatter E LLRs back onto the 3*K' soft-bit stream
// (LLRs at positions that were not transmitted stay 0). Kp is the per-sub-block length.
void lte_rate_recover_turbo(const float* llr, int E, int Kp, int rv, std::vector<float>& d3llr);

// Inverse of lte_rate_match_conv.
void lte_rate_recover_conv(const float* llr, int E, int Kp, std::vector<float>& d3llr);

}  // namespace phy::coding
