// phy/nr/pdcch.h
// NR PDCCH / DCI processing.
//   * TS 38.212 7.3.2/7.3.3/7.3.4: CRC24C with RNTI masking, Polar, rate matching.
//   * TS 38.211 7.3.2.3: PDCCH scrambling (c_init = n_RNTI*2^16 + n_ID).
#pragma once

#include <cstdint>
#include <vector>

#include "phy/common/types.h"

namespace phy::nr {

// Encode a DCI message: dciBits (12..140) -> rate-matched codeword of length E.
// The CRC24C is computed over a 24-ones prefix + the DCI bits (the 5G Toolbox
// construction) and then XOR-masked with the RNTI.
void dci_encode(const std::uint8_t* dci, int Kin, int rnti, int E, bvec& out);

// Decode E LLRs with the given RNTI. Returns true and fills `dci` if the masked CRC24C
// checks out (Kin = E-derived length must be provided by the caller).
bool dci_decode(const float* llr, int E, int rnti, int Kin, bvec& dci);

// PDCCH scrambling over the coded bits (in place), TS 38.211 7.3.2.3.
void pdcch_scramble(bvec& bits, int nid, int nrnti);
// Descrambling of coded-bit LLRs (sign flip).
void pdcch_descramble_llr(fvec& llr, int nid, int nrnti);

// Masked CRC24C helper (exposed for tests): the 24-bit CRC of a 24-ones prefix + `dci`,
// XOR-ed with the low 16 bits of `rnti`.
std::uint32_t dci_crc(const std::uint8_t* dci, int Kin, int rnti);

// ---- PDCCH resource mapping (TS 38.211 7.3.2.2 / 7.4.1.3) ----
// CORESET of `n_rb` RBs x `duration` symbols. REG = 1 RB x 1 symbol, ordered time-first
// (all RBs of symbol 0, then symbol 1, ...). 1 CCE = 6 REGs.
// Per REG: 9 PDCCH data REs (subcarriers 0,2,3,4,6,7,8,10,11) + 3 DM-RS REs (1,5,9).
// Indices are linear within the CORESET grid: sym*(12*n_rb) + rb*12 + subcarrier.
//
// `interleaved`: false -> non-interleaved CCE-to-REG mapping (L=6, f(x)=x, the default).
// true -> interleaved per 38.211 7.3.2.2: REG bundle size `L` (L=6 for non-interleaved; for
// interleaved L in {2,6} when duration==1, L in {duration,6} otherwise), interleaver rows `R`
// in {2,3,6}, and `n_shift` (0..274; defaults to cell id). f(x) = (r*C + c + n_shift) mod
// (N_reg/L), x = c*R + r, C = N_reg/(L*R).
void pdcch_re_indices(int n_rb, int duration, int al, int cce_start, std::vector<int>& data_idx,
                      std::vector<int>& dmrs_idx, bool interleaved = false, int L = 6, int R = 2,
                      int n_shift = 0);

// PDCCH DM-RS symbols: 3 QPSK values per REG (AL*18 in total).
void pdcch_dmrs(int ncellid, int n_rnti, int al, cvec& out);

}  // namespace phy::nr
