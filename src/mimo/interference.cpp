#include "phy/mimo/interference.h"

#include <cmath>

namespace phy::mimo {

void add_mimo_interference(std::vector<cvec>& rx_ports, float signal_power, float sir_db, rnd::Rng& rng) {
  if (sir_db >= 90.f) return;
  const float var = signal_power / std::pow(10.f, sir_db / 10.f);
  const float sigma = std::sqrt(var / 2.f);
  for (auto& port : rx_ports)
    for (auto& v : port) v += cf(sigma * rng.gauss(), sigma * rng.gauss());
}

}  // namespace phy::mimo
