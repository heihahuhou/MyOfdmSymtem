// phy/nr/prach.h
// NR PRACH preamble generation and detection (TS 38.211 6.3.3, TS 38.213 8).
//   * Long preamble: L_RA = 839 (formats 0-3); short preamble: L_RA = 139 (formats A/B/C).
//   * Preamble = cyclic shift of a Zadoff-Chu root sequence; the shift index selects the
//     preamble, and the residual correlation peak position gives the timing advance.
//   * Detection is a frequency-domain correlation: the DFT of a ZC sequence is another ZC
//     sequence up to a phase, so correlating with conj(ZC) and IDFT-ing yields a peak whose
//     position encodes (cyclic shift + timing offset).
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "phy/common/types.h"

namespace phy::nr {

struct PrachFormatInfo {
  std::string name{"0"};
  int L_ra = 839;     // preamble sequence length
  int n_cs = 15;      // cyclic shift step (unrestricted set, illustrative value)
  int n_shifts = 0;   // number of cyclic shifts per root (floor(L_ra / n_cs))
};

// Long (839) / short (139) preamble configuration. Only the unrestricted cyclic-shift set
// is modelled; restricted sets (high-speed) are a refinement.
PrachFormatInfo prach_format(const std::string& name);

// Time-domain preamble for root u and cyclic shift index cv_idx (shift = cv_idx*n_cs).
void prach_preamble(const PrachFormatInfo& f, int u, int cv_idx, cvec& out);

struct PrachDetectResult {
  bool detected = false;
  int cv_idx = -1;      // detected cyclic shift index
  int ta_samples = 0;   // residual timing offset in samples (after removing the shift)
  float peak = 0.f;     // peak magnitude
  float noise = 0.f;    // mean magnitude (noise floor reference)
};

// Frequency-domain PRACH detection for one root sequence. `rx_freq` holds L_ra bins.
// `max_ta` bounds the searched timing window (in samples).
//
// The unambiguous timing window is |ta| <= n_cs/2: beyond that, a residual delay is
// indistinguishable from an adjacent cyclic shift. This is inherent to cyclic-shift-based
// PRACH (N_CS must exceed the cell's maximum round-trip delay), not an implementation gap.
PrachDetectResult prach_detect(const PrachFormatInfo& f, int u, const cvec& rx_freq, int max_ta);

}  // namespace phy::nr
