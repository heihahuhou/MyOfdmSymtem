// phy/coding/ldpc.h
// NR LDPC encoder (TS 38.212 5.3.2). Base graph matrices (8 shift sets each) and lifting
// sizes come from the generated nr_tables.h. The encoder outputs the FULL codeword of
// length N = N_b*Zc (the first 2*Zc systematic bits are the punctured ones; rate matching
// handles their removal). Decoder (layered min-sum BP) will live alongside this.
#pragma once

#include <cstddef>
#include <cstdint>

#include "phy/common/types.h"

namespace phy::coding {

enum class LdpcBg { BG1 = 1, BG2 = 2 };

struct LdpcParams {
  int bgn = 1;
  int K_b = 22;   // systematic columns in the base graph
  int N_b = 68;   // total base graph columns
  int M_b = 46;   // base graph rows
  int Zc = 0;     // lifting size
  int K = 0;      // information bits = K_b * Zc
  int N = 0;      // full codeword bits = N_b * Zc
};

// Derive lifting size Zc and base graph dimensions for an information length K.
// Throws std::runtime_error if K is not a supported code block size.
LdpcParams ldpc_params(int bgn, int K);

// 0-based lifting-size set index (which shift-value set to use).
int ldpc_set_index(int Zc);

// Full encoding: info[0..K-1] -> codeword[0..N-1] (N = N_b*Zc, includes 2*Zc punctured bits).
void ldpc_encode(const std::uint8_t* info, int K, int bgn, bvec& codeword);

// Layered normalized min-sum belief-propagation decoder.
// llr_in has length N (N_b*Zc); the first 2*Zc (punctured) entries must be set to 0.
// llr_out receives the final LLRs (length N). alpha is the normalization factor (typ. 0.75).
void ldpc_decode(const float* llr_in, int K, int bgn, int max_iter, float alpha, fvec& llr_out);

// Decode and hard-decide the first K (information) LLRs into bits.
void ldpc_decode_bits(const float* llr_in, int K, int bgn, int max_iter, float alpha, bvec& info_bits);

// LDPC rate matching (TS 38.212 5.4.2) of a full codeword (length N_b*Zc; first 2*Zc
// bits are punctured, info occupies [0..K-1], filler at [K-F..K-1]) to E bits.
// rv in 0..3, Qm = modulation order (1/2/4/6/8).
void ldpc_rate_match(const std::uint8_t* coded, int K, int F, int bgn, int E, int rv, int Qm, bvec& out);

// Inverse: recover E rate-matched LLRs back to full-codeword LLRs (length N_b*Zc).
// Filler bits get a large positive LLR (known 0), non-transmitted / punctured bits get 0.
void ldpc_rate_recover(const float* llr, int K, int F, int bgn, int E, int rv, int Qm, fvec& out);

}  // namespace phy::coding
