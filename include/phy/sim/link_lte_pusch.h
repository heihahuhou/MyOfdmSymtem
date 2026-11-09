// phy/sim/link_lte_pusch.h
// M4: LTE PUSCH link-level simulation with SC-FDMA (DFT-spread OFDM), single antenna.
// TB -> CRC24A -> segmentation -> turbo encode -> rate matching -> scramble -> QAM ->
// DFT spreading -> PUSCH DM-RS (ZC) -> SC-FDMA -> channel -> DM-RS estimation ->
// equalization -> IDFT -> soft demod -> descramble -> rate recovery -> turbo decode -> CRC.
#pragma once

#include <string>

#include "phy/sim/common_config.h"
#include "phy/sim/report.h"

namespace phy::sim {

struct LtePuschConfig : LinkConfig {
  int tbs{2216};
  int n_cell_id{42};
  int cyclic_shift{0};
  int max_iter{8};
  std::string channel{"awgn"};
  double doppler_hz{5.0};
  double delay_spread_ns{100.0};
};

SweepResult run_lte_pusch_sweep(const LtePuschConfig& cfg, bool verbose = true);

}  // namespace phy::sim
