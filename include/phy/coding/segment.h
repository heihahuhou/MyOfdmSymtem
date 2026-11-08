// phy/coding/segment.h
// NR LDPC code block segmentation and CB-CRC attachment (TS 38.212 5.2.2).
// Given a transport block (after TB CRC), splits it into code blocks with type-24B CRC
// and filler bits so each block is a valid LDPC encoder input length K = K_b_enc * Zc.
#pragma once

#include <cstdint>
#include <vector>

#include "phy/common/types.h"

namespace phy::coding {

struct LdpcSegInfo {
  int B = 0;     // transport block size (post TB-CRC)
  int bgn = 1;   // base graph number (1 or 2)
  int C = 1;     // number of code blocks
  int K = 0;     // bits per code block (incl. CB-CRC and filler) = encoder input length
  int Zc = 0;    // selected lifting size
  int Kb = 22;   // effective Kb (may be < 10 for BG2 small blocks; only drives Zc selection)
  int Kd = 0;    // bits per code block excluding filler
  int L = 0;     // CB-CRC length (0 or 24)
  int F = 0;     // filler bits per code block
};

LdpcSegInfo ldpc_segmentation_info(int B, int bgn);

// Segment `tb` (B bits) into C code blocks of K bits each:
//   [ data (ceil(B/C)) | CRC24B (only if C > 1) | filler (0) ]
void ldpc_segment(const std::uint8_t* tb, int B, int bgn, std::vector<bvec>& cbs);

// Recover the transport block from segmented code blocks (inverse of ldpc_segment).
void ldpc_desegment(const std::vector<bvec>& cbs, int B, int bgn, bvec& tb);

}  // namespace phy::coding
