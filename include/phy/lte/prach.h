// phy/lte/prach.h
// LTE random-access preamble (TS 36.211 5.7). Formats 0-3 use N_ZC = 839 with a 1.25 kHz
// subcarrier spacing; format 4 uses N_ZC = 139. The preamble is a cyclic shift of a
// Zadoff-Chu root sequence.
#pragma once

#include <string>
#include <vector>

#include "phy/common/types.h"

namespace phy::lte {

struct PrachFormatInfo {
  int format = 0;
  int n_zc = 839;       // ZC sequence length
  int total_samples = 0; // preamble waveform length at the PRACH sample rate
  int tot_subframes = 0;
};

// Format table (TS 36.211 Table 5.7.1-1), validated against ltePRACH's reported lengths.
PrachFormatInfo lte_prach_format(int format);

// ZC preamble for root u and cyclic shift index cv_idx (shift = cv_idx * n_cs).
void lte_prach_preamble(int n_zc, int u, int cv, cvec& out);

// Physical root sequence number u for a logical root sequence index (TS 36.211 Table
// 5.7.2-4, preamble formats 0-3). Logical index in [0, 837] maps to u in [1, 838].
int lte_prach_physical_root(int logical_index);

// Cyclic shift N_CS for a zeroCorrelationZoneConfig value (TS 36.211 Table 5.7.2-2).
// `set_type`: 0 = unrestricted, 1 = restricted type A, 2 = restricted type B.
// Returns -1 when the config has no valid N_CS for the requested set (e.g. config 15 in a
// restricted set).
int lte_prach_ncs(int zero_correlation_zone_config, int set_type);

// Frequency-domain correlation detector (same structure as the NR PRACH detector).
struct PrachDetectResult {
  bool detected = false;
  int cv = -1;
  int ta_samples = 0;
  float peak = 0.f;
  float noise = 0.f;
};

PrachDetectResult lte_prach_detect(int n_zc, int u, const cvec& rx_freq);

}  // namespace phy::lte
