// phy/nr/dmrs.h
// PDSCH DM-RS generation (TS 38.211 6.4.1.1.1), configuration type 1 (comb-2).
// M1 scope: single front-loaded DM-RS symbol, single port (CDM group 0), pilots on
// even subcarriers. The odd subcarriers of the DM-RS symbol are left empty.
#pragma once

#include <cstdint>

#include "phy/common/types.h"

namespace phy::nr {

struct DmrsConfig {
  int n_id = 0;     // N_ID (scrambling identity)
  int n_scid = 0;   // n_SCID (0 or 1)
  int l0 = 2;       // first DM-RS symbol index (PDSCH mapping type A, position 2)
};

// Generates the QPSK DM-RS sequence for one symbol. Output size = n_sc / 2, one value
// per even subcarrier (k = 2*m). Reference equation:
//   r(m) = (1/sqrt(2))*(1 - 2*c(2m)) + j*(1/sqrt(2))*(1 - 2*c(2m+1))
//   c_init = (2^17*(N_symb_slot*n_sf + l + 1)*(2*N_ID + 1) + 2*N_ID + n_SCID) mod 2^31
void pdsch_dmrs_type1(const DmrsConfig& cfg, int slot, int n_sc, cvec& pilots_even);

}  // namespace phy::nr
