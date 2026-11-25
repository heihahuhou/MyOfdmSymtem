// phy/lte/pdcch_link.h
// M4: LTE PDCCH link with blind decoding.
// DCI -> CRC16+RNTI -> tail-biting convolutional code -> rate matching -> multiplexing ->
// scrambling -> QPSK -> REG mapping (control region, CRS excluded) -> OFDM -> channel ->
// CRS estimation -> equalization -> descrambling -> blind search over aggregation levels.
//
// The CCE-to-REG mapping follows TS 36.211 6.8.5: the PDCCH quadruplets pass through the
// 32-column sub-block interleaver (36.212 Table 5.1.4-2), are cyclically shifted by
// N_cell_id, and are mapped to the free REGs (excluding PCFICH/PHICH) frequency-first.
#pragma once

#include <string>

#include "phy/sim/common_config.h"
#include "phy/sim/report.h"

namespace phy::sim {

struct LtePdcchConfig : LinkConfig {
  int n_pdcch_sym{2};   // CFI (control region symbols)
  int dci_len{27};      // DCI payload bits
  int true_al{4};       // transmitted aggregation level
  int n_cell_id{42};
  std::string channel{"awgn"};
  double doppler_hz{5.0};
  double delay_spread_ns{100.0};
};

SweepResult run_lte_pdcch_sweep(const LtePdcchConfig& cfg, bool verbose = true);

}  // namespace phy::sim
