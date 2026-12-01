// phy/lte/ctrl.h
// LTE downlink control channels: PDCCH (DCI processing, TS 36.212 5.3.3) and PCFICH
// (TS 36.211 6.7 / 36.212 5.3.4).
#pragma once

#include <cstdint>
#include <vector>

#include "phy/common/types.h"
#include "phy/lte/ofdm.h"

namespace phy::lte {

// DCI processing: CRC16 with RNTI masking + tail-biting rate-1/3 convolutional coding +
// rate matching to `outlen` (72 * 2^PDCCHFormat).
void lte_dci_encode(const std::uint8_t* dci, int K, int rnti, int outlen, bvec& out);

// Decode `outlen` LLRs with the given RNTI. Returns true when the masked CRC16 matches.
bool lte_dci_decode(const float* llr, int outlen, int rnti, int K, bvec& dci);

// PDCCH scrambling (TS 36.211 6.8.5): c_init = floor(n_s/2) * 2^9 + N_ID^cell.
void lte_pdcch_scramble(bvec& bits, int n_cell_id, int ns);
void lte_pdcch_descramble_llr(fvec& llr, int n_cell_id, int ns);

// PCFICH: CFI (1..3) -> 32-bit codeword (TS 36.212 Table 5.3.4-1) -> scrambling -> QPSK.
// Returns 16 QPSK symbols.
void lte_pcfich(int cfi, int n_cell_id, int ns, cvec& symbols);

// CFI index into the 32-bit PCFICH codeword table (exposed for validation).
const std::uint8_t* lte_pcfich_codeword(int cfi);

// PBCH transport-channel processing (TS 36.212 5.3.1): 24-bit MIB -> CRC16 masked by the
// antenna-port configuration -> tail-biting rate-1/3 convolutional coding -> rate matching
// to 1920 bits. `n_ports` is 1, 2 or 4.
void lte_bch_encode(const std::uint8_t* mib24, int n_ports, bvec& out1920);

// Decode 1920 LLRs; returns true when the masked CRC16 checks out and fills the 24-bit MIB.
bool lte_bch_decode(const float* llr1920, int n_ports, bvec& mib24);

// CRC16 mask applied to the PBCH parity bits for a given antenna-port count.
std::uint16_t lte_bch_crc_mask(int n_ports);

// PHICH symbol generation (TS 36.211 6.9): HI bit -> 3 repetitions -> BPSK -> scrambling ->
// orthogonal spreading (TS 36.211 Table 6.9.1-2, normal CP, N_SF = 4). Returns 12 symbols.
// `n_seq` is the PHICH sequence index within the group, 0..7: indices 0..3 use the real
// Walsh codes (I branch), indices 4..7 use the same codes multiplied by j (Q branch).
//
// The 12 symbols depend only on (n_seq, hi, N_ID, n_s); the group index selects which 3 REGs
// carry them but does not alter the symbols themselves (verified against ltePHICH at 50 RB
// where two groups exist).
void lte_phich(int n_group, int n_seq, int hi, int n_cell_id, int ns, cvec& symbols);

// PDCCH REG-to-RE mapping (TS 36.211 6.8.5). Builds the full control-region REG list
// (clause 6.2.4), marks the REGs occupied by PCFICH/PHICH, then applies the 32-column
// sub-block interleaver (TS 36.212 5.1.4.2.1, Table 5.1.4-2) and the N_cell_id cyclic shift
// to the PDCCH quadruplets, mapping them to the remaining (free) REGs.
//
//   regs        : all control-region REGs (each a vector of 4 linear RE indices l*n_sc+k),
//                 in the clause-6.2.4 numbering order.
//   pcfich_regs : indices (into `regs`) of the 4 REGs used by PCFICH.
//   phich_regs  : indices (into `regs`) of the 3*N_group REGs used by PHICH.
//   cce_start   : first CCE index; al = aggregation level (1/2/4/8); 9 REGs per CCE.
//   re          : output, the linear RE indices carrying the (cce_start..cce_start+al-1) CCEs,
//                 in transmission order.
void lte_pdcch_reg_indices(const LteOfdmParams& p, int n_cell_id, int n_pdcch_sym,
                           std::vector<std::vector<int>>& regs, std::vector<int>& pcfich_regs,
                           std::vector<int>& phich_regs, int cce_start, int al, std::vector<int>& re);

// PHICH resource-element mapping (TS 36.211 6.9.3). Returns, for PHICH group `m`, the 12
// linear RE indices (l*n_sc + k) that carry its 3 REGs (4 REs each), in transmission order
// (REG i = 0,1,2 → the 4 REs of that REG).
//
//   n_group   : total number of PHICH groups (N_group^PHICH), already derived from Ng.
//   duration  : "normal" (all 3 REGs in OFDM symbol 0) or "extended" (REGs across symbols
//               0,1,2 per 6.9.3 step 7).
//   n_pdcch_sym: control-region width (must be >= 3 for extended duration).
//   re        : output, 12 linear RE indices for group `m`.
//
// The REG positions follow 6.9.3 step 8: n̄_i = (N_ID^cell + m + floor(i·n0/3)) mod n0, where
// n0 is the number of symbol-0 REGs not used by PCFICH. This complements the PDCCH mapping
// (lte_pdcch_reg_indices) but is PHICH-only so it can honour Ng / CP / duration independently.
void lte_phich_reg_indices(const LteOfdmParams& p, int n_cell_id, int n_pdcch_sym,
                           const std::string& duration, int n_group, int m, std::vector<int>& re);

// PBCH resource elements (TS 36.211 6.6.4): the 240 REs of the centre 72 subcarriers in the
// 4 PBCH symbols (l = 7..10, normal CP), excluding every possible CRS position (the UE does
// not yet know the antenna-port count, so all 4 ports' CRS are avoided). `re` holds linear
// indices (l*n_sc + k); `ks`/`ls` give the same positions unpacked. 240 REs x 2 bits = the
// 480 transmitted bits (the 1920-bit codeword is 16 repetitions of the 120 coded bits, so
// any 4 repetitions are equivalent).
void lte_pbch_indices(int n_rb, int n_cell_id, bool extended_cp, std::vector<int>& re,
                      std::vector<int>& ks, std::vector<int>& ls);

// PBCH scrambling (TS 36.211 6.6.1): c_init = N_ID^cell, re-initialized every radio frame
// with nf mod 4 == 0. `bits` is the 1920-bit (normal CP) codeword for the whole 40 ms TTI;
// the scrambling sequence runs across all 1920 bits. Each of the 4 radio frames carries one
// 240-symbol (480-bit) block at a different scrambling phase.
void lte_pbch_scramble(bvec& bits, int n_cell_id);
void lte_pbch_descramble_llr(fvec& llr, int n_cell_id);

}  // namespace phy::lte
