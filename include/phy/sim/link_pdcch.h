// phy/sim/link_pdcch.h
// M3: PDCCH link with blind decoding. DCI -> masked-CRC Polar -> rate match -> scramble ->
// QPSK -> CORESET REGs (+DM-RS) -> CP-OFDM -> channel -> PDCCH-DMRS estimation ->
// equalization -> soft demod -> descramble -> blind search over aggregation levels.
#pragma once

#include <string>

#include "phy/sim/common_config.h"
#include "phy/sim/report.h"

namespace phy::sim {

struct PdcchConfig : LinkConfig {
  int ncellid{499};        // also the PDCCH scrambling n_ID
  int dci_len{40};         // DCI payload bits (12..140)
  int true_al{4};          // transmitted aggregation level
  int cce_start{0};        // first CCE of the PDCCH candidate
  std::string channel{"awgn"};
  double doppler_hz{5.0};
  double delay_spread_ns{100.0};
};

// errors = failed detections, bits = trials. ber_theory = false-alarm rate.
SweepResult run_pdcch_sweep(const PdcchConfig& cfg, bool verbose = true);

}  // namespace phy::sim
