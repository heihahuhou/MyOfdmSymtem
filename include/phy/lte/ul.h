// phy/lte/ul.h
// LTE uplink: SC-FDMA numerology, PUSCH demodulation reference signals (TS 36.211 5.5.1 /
// 5.5.2) and PUSCH scrambling.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "phy/common/types.h"

namespace phy::lte {

// SC-FDMA FFT size: the smallest power of two >= 12*N_RB/0.85 (bandwidth occupancy <= 85%).
int lte_scfdma_nfft(int n_rb);

// PUSCH DM-RS configuration (the subset of UE-specific parameters that matters here).
struct LtePuschConfig {
  int n_cell_id = 0;
  int cyclic_shift = 0;      // n1_DMRS (CyclicShift, 0..7)
  int dyn_cyclic_shift = 0;  // n2_DMRS (DynCyclicShift, 0..7)
  int seq_group = 0;         // delta_SS
  std::string hopping = "Off";  // Off | Group | Sequence
  int n_tx_ants = 1;
};

// LTE uplink base sequence with cyclic shift (TS 36.211 5.5.1.2 / 5.5.1.4):
//   r^(alpha)(n) = exp(j*alpha*n) * x_q(n mod N_ZC),  alpha = 2*pi*n_cs/12,
//   q = floor(N_ZC*(u+1)/31 + 0.5) + v,  N_ZC = largest prime < M_sc.
// This is the verified core (0/1536 vs ltePUSCHDRS when fed the reference u/v/n_cs).
// `q_out` / `nzc_out` report the derived values.
void lte_ul_sequence(int m_sc, int u, int v, int n_cs, cvec& out, int* q_out = nullptr, int* nzc_out = nullptr);

// Per-slot derived quantities (exposed for validation).
struct PuschDmrsSlotInfo {
  int u = 0;    // sequence group number
  int v = 0;    // sequence index
  int q = 0;    // root ZC index
  int n_cs = 0; // cyclic shift, alpha = 2*pi*n_cs/12
  int n_zc = 0; // prime sequence length
};

// PUSCH DM-RS symbols for one subframe: 2 slots x 12*n_rb_alloc subcarriers, concatenated
// slot by slot. `slot_info` receives the derived per-slot parameters (2 entries).
void lte_pusch_dmrs(const LtePuschConfig& cfg, int n_rb_alloc, int prb_start, cvec& symbols,
                    std::vector<PuschDmrsSlotInfo>& slot_info);

// PUSCH scrambling (TS 36.211 5.3.1): c_init = n_RNTI*2^14 + q*2^13 + floor(n_s/2).
void lte_pusch_scramble(bvec& bits, int rnti, int q, int ns);
void lte_pusch_descramble_llr(fvec& llr, int rnti, int q, int ns);

// SC-FDMA modulation: DFT-spread each symbol over `n_rb_alloc` RBs, map to PRB `prb_start`
// of an n_rb_fft-wide grid, add cyclic prefixes.
void lte_scfdma_modulate(int n_rb_alloc, int prb_start, int n_rb_fft, bool extended_cp,
                         const std::vector<cf>& grid_symbols, int n_sym, cvec& out);

}  // namespace phy::lte
