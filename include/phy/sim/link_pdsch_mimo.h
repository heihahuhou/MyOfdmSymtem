// phy/sim/link_pdsch_mimo.h
// M5: coded spatial-multiplexing PDSCH link with a compact DFT precoder codebook,
// flat/frequency-selective Rayleigh MIMO channel, ZF/MMSE-style receiver, optional
// AMC (CQI->MCS), snapshot interference and scalar TX power control.
#pragma once

#include <string>

#include "phy/sim/common_config.h"
#include "phy/sim/report.h"

namespace phy::sim {

struct PdschMimoConfig : LinkConfig {
  int n_tx = 2;               // transmit antenna ports
  int n_rx = 2;               // receive antenna ports
  int n_layers = 2;           // transmission layers (rank), <= min(n_tx, n_rx)
  int pmi = -1;               // -1 = auto from the M5 codebook; otherwise explicit PMI
  bool amc = false;           // true = derive MCS from effective SINR (CQI feedback)
  double code_rate = 0.5;     // used when amc == false
  float sir_db = 90.f;        // >=90 disables the interference model
  float tx_power_db = 0.f;    // scalar power control applied to all TX ports
  std::string channel{"rayleigh"};  // "rayleigh" (i.i.d. per subcarrier) or "awgn" (identity H)
  std::string csi{"dmrs"};    // "dmrs" = estimate from multi-port DM-RS; "ideal" = true H
  int dmrs_l0 = 2;            // DM-RS symbol index
  int n_id = 0;               // DM-RS scrambling identity (N_ID)
  int ldpc_iter = 20;
};

SweepResult run_pdsch_mimo_sweep(const PdschMimoConfig& cfg, bool verbose = true);

}  // namespace phy::sim
