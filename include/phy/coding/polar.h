// phy/coding/polar.h
// NR Polar coding (TS 38.212 5.3.1): polar encode (mother code + rate matching) and a
// successive-cancellation (SC) decoder with rate recovery. Downlink config: nMax = 9,
// input interleaving iIL = true (covers PBCH and DCI). PC-Polar (18 <= K <= 25) is also
// supported by the encoder; the SC decoder treats parity-check bits as ordinary info bits
// (SCL with parity/CRC pruning is a later enhancement).
#pragma once

#include <vector>

#include "phy/common/types.h"

namespace phy::coding {

struct PolarInfo {
  int K = 0;
  int E = 0;
  int N = 0;   // mother code length (power of two)
  int n = 0;   // log2(N)
  int nPC = 0;
  bvec frozen;            // length N, 1 = frozen
  std::vector<int> qI;    // info (+PC) bit indices, most-reliable-first
  std::vector<int> qPC;   // parity-check bit indices (PC-Polar only)
};

int polar_get_n(int K, int E, int nMax);
void polar_construct(int K, int E, int nMax, PolarInfo& info);

// Interleaving maps (0-based output indices).
std::vector<int> polar_input_interleave(int K);    // TS 38.211 Table 5.3.1.1-1
std::vector<int> polar_subblock_interleave(int N); // TS 38.212 5.4.1.1

// Mother codeword (length N) and rate matching (length E).
void polar_encode_mother(const std::uint8_t* msg, int K, int E, int nMax, bool iIL, bvec& coded);
void polar_rate_match(const bvec& coded, int K, int E, bvec& out);

// Encode + rate match -> E bits.
void polar_encode(const std::uint8_t* msg, int K, int E, int nMax, bool iIL, bvec& out);

// Successive-cancellation decoding with rate recovery. llr_in has length E.
// Returns the K information bits (de-interleaved).
void polar_decode_sc(const float* llr_in, int K, int E, int nMax, bool iIL, bvec& out);

// Successive-cancellation LIST decoding (SCL) with rate recovery. Maintains `list_size` paths,
// splitting on each information bit and pruning to the best `list_size` by path metric (PM).
// Returns the K information bits of the best path (smallest PM). With a CRC appended to the
// message (CA-SCL) the caller can run SCL and then select the first CRC-passing path among the
// surviving list; here we return the single best path. Falls back to SC when list_size == 1.
// Returns the list of (PM, decoded-bits) for the surviving paths, sorted by PM ascending, so
// the caller can CRC-prune; `best` is out[0].
void polar_decode_scl(const float* llr_in, int K, int E, int nMax, bool iIL, int list_size,
                      bvec& out, std::vector<float>* pms = nullptr);

}  // namespace phy::coding
