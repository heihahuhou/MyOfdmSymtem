// phy/mimo/interference.h
// Simple snapshot multi-user / multi-cell interference model for M5.
#pragma once

#include "phy/common/random.h"
#include "phy/common/types.h"

namespace phy::mimo {

// Adds CN(0, signal_power / SIR) interference samples independently to each RX port/RE.
// sir_db >= 90 is treated as "interference disabled".
void add_mimo_interference(std::vector<cvec>& rx_ports, float signal_power, float sir_db, rnd::Rng& rng);

}  // namespace phy::mimo
