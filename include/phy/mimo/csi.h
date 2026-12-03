// phy/mimo/csi.h
// M5 CSI feedback: PMI/RI selection by capacity search and CQI from post-precoding capacity.
#pragma once

#include "phy/mimo/amc.h"
#include "phy/mimo/matrix.h"

namespace phy::mimo {

struct CsiReport {
  int ri = 1;
  int pmi = 0;
  int cqi = 1;
  float capacity_bps_hz = 0.f;
  float sinr_db = -100.f;
  CMatrix W;  // n_tx x ri selected precoder
};

// H is n_rx x n_tx. Searches rank 1..max_layers and the M5 DFT codebook for the
// capacity-maximizing (RI, PMI) pair. noise_var is the per-RX-RE complex noise variance.
CsiReport select_csi(const CMatrix& H, int max_layers, float noise_var, int n_tx);

// W is the applied precoder (n_tx x layers); total TX power is normalized by sqrt(layers).
CMatrix effective_channel(const CMatrix& H, const CMatrix& W);

}  // namespace phy::mimo
