// phy/sim/link_pdsch_coded.h
// M3: coded PDSCH end-to-end link. Transport block -> CRC24A -> code block segmentation
// -> LDPC encode -> rate matching -> concatenate -> scramble -> QAM -> DMRS grid ->
// CP-OFDM -> channel -> LS/LMMSE channel estimation -> soft demod -> de-rate-match ->
// LDPC decode -> de-segmentation -> CRC check -> BLER.
#pragma once

#include <string>

#include "phy/sim/common_config.h"
#include "phy/sim/report.h"

namespace phy::sim {

struct PdschCodedConfig : LinkConfig {
  double code_rate{0.5};          // target code rate
  std::string channel{"awgn"};    // awgn | epa | eva | etu | tdl_a
  double doppler_hz{5.0};
  double delay_spread_ns{100.0};
  int dmrs_l0{2};                 // DM-RS symbol index
  int est_smooth{5};              // channel estimation smoothing window
  std::string fade_mode{"per_slot"};
  int ldpc_iter{20};              // LDPC decoder iterations
  int max_retx{0};                // max HARQ retransmissions (0 = no HARQ, RV0 only)
  bool transform_precoding{false};  // PUSCH DFT-s-OFDM: DFT-precoded data + full-subcarrier DMRS
};

SweepResult run_pdsch_coded_sweep(const PdschCodedConfig& cfg, bool verbose = true);

}  // namespace phy::sim
