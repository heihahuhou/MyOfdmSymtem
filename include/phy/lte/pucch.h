// phy/lte/pucch.h
// LTE PUCCH format 1/1a/1b (TS 36.211 5.4.1). The preamble-side structure is:
//   d(0) from the ACK/NACK bit(s) -> orthogonal cover w (length 4, one per data symbol) ->
//   base sequence with per-symbol cyclic shift -> cell-specific scrambling.
// Data symbols are l = {0,1,5,6} in each slot (normal CP); DMRS occupies 2,3,4.
#pragma once

#include <cstdint>
#include <vector>

#include "phy/common/types.h"

namespace phy::lte {

// Derived parameters for one resource index (exposed for validation).
struct Pucch1Info {
  int u = 0;             // sequence group
  int n_cs[2][4] = {};   // [slot][data symbol] cyclic shift
  int orth[2] = {};      // orthogonal cover index per slot
  int scr_phase[2] = {}; // scrambling phase per slot (0 => 1, 1 => j)
};

// Resource index -> (orthogonal cover index, scrambling phase) per slot, DeltaShift = 1.
// Derived from ltePUCCH1: orth0 = floor(n1/12) mod 3, orth1 = floor(n1/4) mod 3.
void lte_pucch1_resource_map(int n1_pucch, int& orth0, int& orth1, int& scr0, int& scr1);

// Generate the 96 PUCCH format 1a/1b symbols (2 slots x 4 data symbols x 12 subcarriers).
// `ack` is a vector of 0, 1 or 2 bits (format 1, 1a or 1b).
void lte_pucch1(int n_cell_id, int n_subframe, int n1_pucch, const std::vector<int>& ack,
                cvec& symbols, Pucch1Info* info = nullptr);

}  // namespace phy::lte
