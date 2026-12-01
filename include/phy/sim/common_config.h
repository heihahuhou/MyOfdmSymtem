// phy/sim/common_config.h
// Common link-level simulation parameters shared by all link sims (OFDM waveform,
// modulation, SNR sweep, stop criteria, scrambling identity).
#pragma once

#include <cstdint>
#include <string>

#include "phy/nr/modulation.h"
#include "phy/nr/ofdm.h"

namespace phy::sim {

struct LinkConfig {
  std::string name{"link"};
  nr::OfdmParams ofdm{};
  nr::Qam qam{nr::Qam::kQAM16};
  nr::BitOrder bit_order{nr::BitOrder::kInterleaved};

  float snr_start_db{0.f};
  float snr_stop_db{20.f};
  float snr_step_db{2.f};

  double target_errors{400.0};
  std::uint64_t max_bits{20'000'000};
  // Minimum number of slots (= independent channel realizations for a block-fading model)
  // to run per SNR point before the error-count criterion may stop the point. Without this,
  // a fading link stops after one slot and the BER curve becomes pure realization noise.
  int min_slots{100};
  std::uint64_t seed{20240501};
  std::uint32_t rnti{0x1234};
  // Monte Carlo worker threads: 1 = sequential (default), 0 = auto (one per core),
  // n > 1 = exactly n. Results are thread-count independent (per-slot RNG seeding).
  int n_threads{1};
};

}  // namespace phy::sim
