// phy/lte/ctrl.h
// LTE downlink control channels: PDCCH (DCI processing, TS 36.212 5.3.3) and PCFICH
// (TS 36.211 6.7 / 36.212 5.3.4).
#pragma once

#include <cstdint>
#include <vector>

#include "phy/common/types.h"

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

}  // namespace phy::lte
