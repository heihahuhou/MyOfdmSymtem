// phy/sim/link_pdsch.h
// M1 link: PDSCH-like uncoded link with a DM-RS symbol, TDL/fading channel,
// LS channel estimation + linear interpolation + 1-tap MMSE equalization.
// Demonstrates the realistic receiver chain vs. the M0 "ideal AWGN" link.
#pragma once

#include <cstdint>
#include <string>

#include "phy/sim/common_config.h"
#include "phy/sim/report.h"

namespace phy::sim {

struct PdschTdlConfig : LinkConfig {
  std::string channel{"epa"};   // awgn | epa | eva | etu | tdl_a
  double doppler_hz{5.0};
  double delay_spread_ns{100.0};  // used by tdl_a
  int dmrs_l0{2};                 // DM-RS symbol index
  int est_smooth{3};              // frequency smoothing window over pilot estimates (1 = off)
  // "per_slot": redraw an independent channel realization every slot (block-fading).
  //             This is the default because it converges the ergodic BER average quickly.
  // "continuous": keep one continuously evolving realization for the whole SNR point
  //             (realistic for very slow fading, but needs a huge number of slots to average).
  std::string fade_mode{"per_slot"};
};

// Bits per slot = (n_sym - 1) * 12*n_rb * bits_per_symbol (the DM-RS symbol carries no data)
std::uint64_t pdsch_slot_bits(const PdschTdlConfig& c);

SweepResult run_pdsch_tdl_sweep(const PdschTdlConfig& cfg, bool verbose = true);

}  // namespace phy::sim
