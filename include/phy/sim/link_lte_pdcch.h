// phy/lte/pdcch_link.h
// M4: LTE PDCCH link with blind decoding.
// DCI -> CRC16+RNTI -> tail-biting convolutional code -> rate matching -> multiplexing ->
// scrambling -> QPSK -> REG mapping (control region, CRS excluded) -> OFDM -> channel ->
// CRS estimation -> equalization -> descrambling -> blind search over aggregation levels.
//
// MAPPING NOTE: the CCE-to-REG mapping here is the simple consecutive one (CCE j occupies
// REGs 9j..9j+8). TS 36.211 6.8.5.2 additionally passes the REGs through a 32-column
// sub-block interleaver, and the PDCCH RE set excludes PCFICH and PHICH resources. Those are
// not reproduced, so the resource positions differ from a real eNB even though TX and RX
// agree (see docs/KNOWN_ISSUES.md).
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
