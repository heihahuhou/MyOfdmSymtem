// phy/sim/link_phich.h
// LTE PHICH link-level simulation (TS 36.211 6.9), single antenna port, one subframe.
//
// The PHICH carries the HARQ ACK/NACK indicator (HI). Multiple PHICHs sharing the same set
// of resource elements form a PHICH group; within a group they are separated by orthogonal
// sequences (Walsh codes) plus I/Q multiplexing. In the specification the resource index
// (n_group^PHICH, n_seq^PHICH) is derived from higher-layer parameters; since this platform
// targets the physical layer, that derivation is intentionally skipped and the indices are
// configured directly.
//
// The link supports multiple PHICHs simultaneously: `channels` holds one entry per PHICH,
// each specifying its group/sequence index and HI bit. All PHICHs of a group are summed on
// the group's 12 resource elements (clause 6.9.3), passed through the OFDM waveform and
// channel, and each one is decoded by despreading with its orthogonal sequence.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "phy/sim/common_config.h"
#include "phy/sim/report.h"

namespace phy::sim {

// One PHICH (per subframe): the group index (which set of 12 REs), the sequence index within
// the group (0..7, see TS 36.211 Table 6.9.1-2), and the HARQ indicator bit (1 = ACK,
// 0 = NACK).
struct PhichChannel {
  int group_index{0};
  int seq_index{0};
  int hi{1};  // 0 or 1
};

struct PhichConfig : LinkConfig {
  // --- PHICH-common (shared by all channels) ---
  int n_cell_id{42};
  bool extended_cp{false};            // cyclic prefix type (affects N_SF and REG layout)
  std::string phich_duration{"normal"};  // "normal" | "extended"
  std::string phich_ng{"1/6"};        // PHICH resource factor: "1/6" | "1/2" | "1" | "2"

  // --- Per-PHICH channels ---
  std::vector<PhichChannel> channels{{0, 0, 1}};

  // --- channel model (shared by all PHICHs) ---
  std::string channel{"awgn"};
  double doppler_hz{5.0};
  double delay_spread_ns{100.0};
};

// Run a PHICH SNR sweep. Reports the ACK/NACK detection error rate (BER over HI bits) per
// SNR point. `verbose` prints per-point progress.
SweepResult run_phich_sweep(const PhichConfig& cfg, bool verbose = true);

}  // namespace phy::sim
