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

// ---- PUCCH format 0/1 (TS 38.211 6.3.2.3) ----
// Format 0/1 carry <= 2 UCI bits by selecting a cyclic shift of a low-PAPR base sequence
// r_{u,v}^{(alpha,0)}(n), alpha = 2*pi*(m0 + m_cs)/12. m0 is the initial cyclic shift
// (initialCyclicShift, 0..11); m_cs encodes the UCI bits (TS 38.213 9.2.3):
//   1 bit  (HARQ-ACK): m_cs in {0 (NACK), 6 (ACK)}
//   2 bits (HARQ-ACK): m_cs in {0, 3, 6, 9}
// Format 1 additionally spreads over multiple symbols with a time-domain OCC and applies
// BPSK/QPSK to the selected sequence.

// Low-PAPR base sequence of length 12 (M_ZC = 12), TS 38.211 5.2.2. Group u (0..29) selects
// the ZC root; the output is the unit-magnitude 12-tap base sequence r_{u,v}(n), v=0.
void pucch_low_papr_base(int u, cvec& out);

// Cyclic-shift the base sequence by alpha = 2*pi*m/12 and return the 12-tap result.
void pucch_cyclic_shift(const cvec& base, int m, cvec& out);

// PUCCH format 0 symbol(s): 12 taps per OFDM symbol (1 or 2 symbols, same sequence per
// symbol). `bits` holds 1 or 2 UCI bits (MSB first); `n_bits` selects the m_cs mapping.
// `m0` is the initial cyclic shift (0..11); `n_sym` in {1,2}.
void pucch0_sequence(const std::uint8_t* bits, int n_bits, int u, int m0, int n_sym, cvec& out);

// PUCCH format 1: same cyclic-shift selection as format 0, plus a per-symbol QPSK/BPSK symbol
// (d) and time-domain OCC w_i. `d` is the modulated UCI symbol (unit magnitude). Returns
// n_sym symbols of 12 taps each. This is the core waveform; the OCC index selection is left
// to the caller (see TS 38.211 Table 6.3.2.4.1-2/3).
void pucch1_sequence(const cvec& base, int m0, int m_cs, cf d, const std::vector<cf>& occ,
                     cvec& out);

// ---- PUCCH format 3/4 (TS 38.211 6.3.2.6) ----
// Both formats carry many UCI bits: scrambling -> modulation -> (format 4 only) block-wise
// spreading + DFT-s-OFDM transform precoding. The input is the ENCODED UCI codeword `uciCW`
// (see uci_encode); scrambling c_init = n_RNTI*2^15 + n_ID (6.3.2.6.1).

// Scrambling for PUCCH format 3/4 (6.3.2.6.1): c_init = n_RNTI*2^15 + n_ID.
void pucch34_scramble(bvec& bits, int nid, int rnti);
void pucch34_descramble_llr(fvec& llr, int nid, int rnti);

// Orthogonal cover code w_n(k) for block-wise spreading (Table 6.3.2.6.3-1/2). `sf` is the
// spreading factor (2 or 4), `occ_idx` the OCC index (0..sf-1). Returns sf complex weights.
void pucch4_occ(int sf, int occ_idx, std::vector<cf>& w);

// PUCCH format 3: scramble + QPSK + map onto M_RB RBs (no transform precoding, N_SF=1).
// `uciCW` has M_bit = 2 * M_symb bits; returns M_symb = M_RB*12 QPSK symbols.
void pucch3_sequence(const bvec& uciCW, int nid, int rnti, int m_rb, cvec& out);

// PUCCH format 4: scramble + QPSK + block-wise spreading (OCC of length sf) + transform
// precoding (DFT) over 12 subcarriers. `uciCW` has 2*M_symb bits; returns sf*M_symb symbols
// (M_symb = 12 per RB). sf in {2,4}, occ_idx in [0, sf).
void pucch4_sequence(const bvec& uciCW, int nid, int rnti, int sf, int occ_idx, cvec& out);

}  // namespace phy::nr
