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
