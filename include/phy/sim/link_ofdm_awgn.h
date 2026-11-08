// phy/sim/link_ofdm_awgn.h
// M0 end-to-end vertical slice: bits -> scrambling -> QAM -> RE grid -> CP-OFDM -> AWGN
// -> demodulation -> LLR -> hard decision -> BER sweep.
// Intentionally excludes channel coding and channel estimation; validates the DSP /
// waveform / modulation / scrambling primitives and gives a performance baseline.
#pragma once

#include <cstdint>
#include <string>

#include "phy/sim/common_config.h"
#include "phy/sim/report.h"

namespace phy::sim {

struct OfdmAwgnConfig : LinkConfig {};

// Bits per slot = n_sym * 12*n_rb * bits_per_symbol
std::uint64_t slot_bits(const OfdmAwgnConfig& c);

SweepResult run_ofdm_awgn_sweep(const OfdmAwgnConfig& cfg, bool verbose = true);

}  // namespace phy::sim
