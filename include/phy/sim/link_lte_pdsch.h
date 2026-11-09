// phy/sim/link_lte_pdsch.h
// M4: LTE PDSCH link-level simulation (single antenna port, one subframe).
// TB -> CRC24A -> code block segmentation -> turbo encode -> rate matching -> scramble ->
// QAM -> PDSCH RE mapping (+CRS) -> CP-OFDM -> channel -> CRS-based estimation ->
// equalization -> soft demod -> descramble -> rate recovery -> turbo decode -> CRC -> BLER.
#pragma once

#include <string>

#include "phy/sim/common_config.h"
#include "phy/sim/report.h"

namespace phy::sim {

struct LtePdschConfig : LinkConfig {
  int n_pdcch_sym{2};      // control region symbols (PDCCH) excluded from the PDSCH
  int tbs{1712};           // transport block size in bits (before CRC24A)
  int n_cell_id{42};
  int max_iter{8};         // turbo decoder iterations
  std::string channel{"awgn"};
  double doppler_hz{5.0};
  double delay_spread_ns{100.0};
};

SweepResult run_lte_pdsch_sweep(const LtePdschConfig& cfg, bool verbose = true);

}  // namespace phy::sim
