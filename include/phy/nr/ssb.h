// phy/nr/ssb.h
// NR SS/PBCH block signals (TS 38.211 7.4.2): PSS, SSS generation, SSB placement into the
// RE grid, and correlation-based cell-ID search (N_ID1 / N_ID2).
#pragma once

#include <cstdint>
#include <vector>

#include "phy/common/types.h"
#include "phy/nr/ofdm.h"

namespace phy::nr {

// 127-length PSS / SSS sequences, values are +/-1 (BPSK symbols).
void pss_sequence(int ncellid, std::vector<std::int8_t>& out);
void sss_sequence(int ncellid, std::vector<std::int8_t>& out);

// Place PSS (symbol pss_sym) and SSS (symbol pss_sym + 2) into a 127-subcarrier window
// starting at subcarrier `sc_offset`.
void ssb_place_pss_sss(int ncellid, OfdmGrid& grid, int pss_sym, int sc_offset);

struct CellIdResult {
  int ncellid = -1;
  int nid1 = -1;   // 0..335
  int nid2 = -1;   // 0..2
  float pss_metric = 0.f;
  float sss_metric = 0.f;
};

// Correlation-based cell search: pss_rx / sss_rx are the 127 received resource elements
// (complex) for the PSS and SSS symbols. Returns the best (N_ID1, N_ID2).
CellIdResult ssb_detect_cell_id(const cvec& pss_rx, const cvec& sss_rx);

}  // namespace phy::nr
