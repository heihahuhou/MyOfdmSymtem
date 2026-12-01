// phy/sim/link_pbch.h
// M4: LTE PBCH end-to-end link. 24-bit MIB -> BCH encode (CRC16 masked + tail-biting
// conv code, 1920 bits) -> PBCH scramble (c_init = N_ID^cell) -> QPSK -> map one radio
// frame's 240 symbols onto the centre-72-subcarrier PBCH REs -> add CRS -> LTE CP-OFDM ->
// channel -> CRS LS channel estimation + equalization -> soft-decode -> BCH decode -> BLER.
#pragma once

#include <string>

#include "phy/sim/common_config.h"
#include "phy/sim/report.h"

namespace phy::sim {

struct PbchConfig {
  std::string name{"pbch"};
  int n_rb{50};                    // DL bandwidth (6/15/25/50/75/100)
  int n_cell_id{0};                // physical cell ID (also the PBCH scrambling c_init)
  int n_ports{1};                  // CRS antenna ports for the BCH CRC mask (1/2/4)
  bool extended_cp{false};
  std::string channel{"awgn"};     // awgn | epa | eva | etu | tdl_a
  double doppler_hz{5.0};
  double delay_spread_ns{100.0};
  std::string fade_mode{"per_slot"};

  float snr_start_db{-15.f};
  float snr_stop_db{5.f};
  float snr_step_db{2.f};
  double target_errors{200.0};
  std::uint64_t max_frames{5'000'000};
  int min_frames{100};
  std::uint64_t seed{20241201};
  // Monte Carlo worker threads: 1 = sequential, 0 = auto, n > 1 = exactly n.
  int n_threads{1};
};

// Run the PBCH link-level BLER sweep. One "trial" is one radio frame carrying one 240-symbol
// block of the 40 ms PBCH TTI (the 1920-bit codeword); the other three blocks' LLRs are zero
// (erased), matching a UE decoding from a single 10 ms frame.
SweepResult run_pbch_sweep(const PbchConfig& cfg, bool verbose = true);

}  // namespace phy::sim
