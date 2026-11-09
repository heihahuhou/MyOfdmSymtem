// phy/nr/uci.h
// NR UCI encoding (TS 38.212 6.3) and PUCCH format 2 waveform (TS 38.211 6.3.2).
// Only the Polar path (A >= 12) is implemented: CRC6/11 + Polar(nMax=10, iIL=false) +
// rate matching with coded-bit (triangular) interleaving.
#pragma once

#include <cstdint>
#include <vector>

#include "phy/common/types.h"

namespace phy::nr {

// Triangular (coded-bit) interleaver permutation for PUCCH/PUSCH, 38.212 5.4.1.3.
// perm[i] is the source index for output position i.
void triangular_perm(int E, std::vector<int>& perm);

// UCI encode: A >= 12 (Polar path). Output is Euci bits.
void uci_encode(const std::uint8_t* uci, int A, int Euci, bvec& out);

// UCI decode. Returns true and fills `uci` if the CRC checks out.
bool uci_decode(const float* llr, int Euci, int A, bvec& uci);

// PUCCH format 2 scrambling (38.211 6.3.2.5.1): c_init = n_RNTI*2^16 + n_ID.
void pucch2_scramble(bvec& bits, int nid, int rnti);
void pucch2_descramble_llr(fvec& llr, int nid, int rnti);

// PUCCH format 2 DM-RS: 4 QPSK symbols per RB per symbol (REs 1,4,7,10).
void pucch2_dmrs(int nid, int rnti, int n_rb, int n_sym, cvec& out);

}  // namespace phy::nr
