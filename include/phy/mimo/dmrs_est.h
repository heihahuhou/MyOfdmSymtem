// phy/mimo/dmrs_est.h
// Multi-port PDSCH DM-RS (TS 38.211 7.4.1.3.1, configuration type 1, single symbol)
// and least-squares channel estimation for the non-ideal-CSI MIMO receiver.
//
// Scope: 1-8 ports, normal CP, one front-loaded DM-RS symbol. Ports sharing a CDM
// group use orthogonal cover codes (OCC); different CDM groups use disjoint subcarriers
// (even/odd). The base QPSK sequence follows the existing nr::pdsch_dmrs_type1 generator.
#pragma once

#include <vector>

#include "phy/common/random.h"
#include "phy/common/types.h"
#include "phy/mimo/matrix.h"

namespace phy::mimo {

struct MultiPortDmrsConfig {
  int n_tx = 2;     // number of DM-RS antenna ports (1..8)
  int n_id = 0;     // scrambling identity N_ID (reuse cell ID)
  int n_scid = 0;   // n_SCID for CDM group 0; group 1 uses n_scid ^ 1
  int l0 = 2;       // OFDM symbol index (metadata; the estimator uses the pilot REs)
};

// One QPSK reference vector per TX port, length n_sc. Entries are zero on subcarriers
// not used by that port; active entries have unit magnitude.
std::vector<cvec> pdsch_dmrs_multi_port(const MultiPortDmrsConfig& cfg, int slot, int n_sc);

// Simulates the DM-RS receive symbols for a known per-subcarrier channel Hk.
// tx_gain is the scalar TX amplitude applied to pilots and data; noise_var is the
// per-RX-RE complex noise variance. Returns one vector per RX port.
std::vector<cvec> observe_dmrs(const std::vector<CMatrix>& Hk, const std::vector<cvec>& refs,
                               int n_rx, float tx_gain, float noise_var, rnd::Rng& rng);

// LS channel estimate at DM-RS subcarriers followed by linear frequency interpolation.
// Returns n_rx x n_tx estimates for every subcarrier (including data-only subcarriers).
std::vector<CMatrix> estimate_channel_from_dmrs(const std::vector<cvec>& rx_pilots,
                                                const std::vector<cvec>& refs, int n_rx,
                                                float tx_gain, int n_sc, int n_fft);

// Mean squared error between the estimate and the true (gain-scaled) channel; useful as
// a link-level diagnostic and for unit tests.
float dmrs_estimation_mse(const std::vector<CMatrix>& estimated,
                          const std::vector<CMatrix>& true_h, float tx_gain);

}  // namespace phy::mimo
