// phy/lte/pdsch.h
// LTE downlink physical channels (TS 36.211): cell-specific reference signals (CRS) and
// the PDSCH resource mapping / scrambling for a single antenna port (port 0).
#pragma once

#include <cstdint>
#include <vector>

#include "phy/common/types.h"
#include "phy/lte/ofdm.h"

namespace phy::lte {

// Cell-specific reference signal indices and symbols for one subframe, antenna port 0.
// `indices` are linear within the grid (l * n_sc + k), ordered as the CRS symbols are mapped.
// `l_sym` / `k_sc` give the same positions unpacked for convenience.
void lte_crs_port0(const LteOfdmParams& p, int n_cell_id, std::vector<int>& indices, cvec& symbols);

// PDSCH resource elements: every RE of the subframe except
//   * the first `n_pdcch_sym` OFDM symbols (control region),
//   * the CRS positions for the configured cell ID.
// Linear indices (l * n_sc + k), in increasing order.
void lte_pdsch_re_indices(const LteOfdmParams& p, int n_cell_id, int n_pdcch_sym, std::vector<int>& idx);

// PDSCH scrambling (TS 36.211 6.3.1): c_init = n_RNTI * 2^14 + q * 2^13 + floor(n_s / 2).
void lte_pdsch_scramble(bvec& bits, int rnti, int q, int ns);
void lte_pdsch_descramble_llr(fvec& llr, int rnti, int q, int ns);

}  // namespace phy::lte
