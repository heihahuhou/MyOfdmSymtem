// phy/mimo/amc.h
// M5 link adaptation: CQI -> MCS table and simple effective-SINR mapping.
#pragma once

#include "phy/nr/modulation.h"

namespace phy::mimo {

struct Mcs {
  int cqi = 1;
  nr::Qam qam = nr::Qam::kQPSK;
  double code_rate = 0.25;
};

inline double spectral_efficiency(const Mcs& m) { return nr::qam_bits(m.qam) * m.code_rate; }

// CQI in [1, 15]; outside values are clamped.
Mcs mcs_from_cqi(int cqi);
int cqi_from_sinr_db(float sinr_db);
int cqi_from_spectral_efficiency(double se);
Mcs mcs_from_sinr_db(float sinr_db);

}  // namespace phy::mimo
