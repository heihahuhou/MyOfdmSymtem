// phy/sim/link_ssb.h
// M3: SS/PBCH block cell-search link. Builds an SSB (PSS + SSS, PBCH left empty), passes it
// through CP-OFDM + channel + AWGN, then performs correlation-based cell-ID search and
// reports the detection success rate versus SNR.
#pragma once

#include <string>

#include "phy/sim/common_config.h"
#include "phy/sim/report.h"

namespace phy::sim {

struct SsbSearchConfig : LinkConfig {
  int true_ncellid{499};
  std::string channel{"awgn"};
  double doppler_hz{5.0};
  double delay_spread_ns{100.0};
};

// errors = failed cell-ID detections, bits = number of trials.
SweepResult run_ssb_search_sweep(const SsbSearchConfig& cfg, bool verbose = true);

// Full SS/PBCH block link: BCH-encoded MIB -> PBCH (+DMRS) + PSS/SSS -> channel ->
// cell search -> PBCH estimation/equalization -> MIB decode. Reports MIB decode failures.
struct SsbFullConfig : LinkConfig {
  int ncellid{499};
  int ibar_ssb{0};   // I_SSB (0..7), also seeds the PBCH DM-RS scrambling
  int sfn{100};
  int hrf{0};
  int Lssb{8};
  int kssb{0};
  std::string channel{"awgn"};
  double doppler_hz{5.0};
  double delay_spread_ns{100.0};
};

SweepResult run_ssb_full_sweep(const SsbFullConfig& cfg, bool verbose = true);

}  // namespace phy::sim
