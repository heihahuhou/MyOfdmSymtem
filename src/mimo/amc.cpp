#include "phy/mimo/amc.h"

#include <algorithm>

namespace phy::mimo {

namespace {

// Compact CQI table used for link-level AMC. Spectral efficiency is Qm*R; rates are
// representative operating points rather than the full 38.214 Table 5.2.2.1-2 list.
constexpr Mcs kMcsTable[15] = {
    {1, nr::Qam::kQPSK, 0.25},   {2, nr::Qam::kQPSK, 0.33},   {3, nr::Qam::kQPSK, 0.50},
    {4, nr::Qam::kQPSK, 0.67},   {5, nr::Qam::kQPSK, 0.80},   {6, nr::Qam::kQAM16, 0.50},
    {7, nr::Qam::kQAM16, 0.63},  {8, nr::Qam::kQAM16, 0.75},  {9, nr::Qam::kQAM16, 0.83},
    {10, nr::Qam::kQAM64, 0.60}, {11, nr::Qam::kQAM64, 0.70}, {12, nr::Qam::kQAM64, 0.80},
    {13, nr::Qam::kQAM64, 0.90}, {14, nr::Qam::kQAM256, 0.80}, {15, nr::Qam::kQAM256, 0.90},
};

// SNR thresholds (dB) roughly aligned with the MBAL/MCS operating points above.
constexpr float kSinrThresholdDb[15] = {
    -6.f, -4.f, -2.f, 0.f, 2.f, 4.f, 6.f, 8.f, 10.f, 12.f, 14.f, 16.f, 18.f, 21.f, 24.f};

}  // namespace

Mcs mcs_from_cqi(int cqi) {
  const int idx = std::clamp(cqi, 1, 15) - 1;
  return kMcsTable[static_cast<std::size_t>(idx)];
}

int cqi_from_sinr_db(float sinr_db) {
  int cqi = 1;
  for (int i = 0; i < 15; ++i)
    if (sinr_db >= kSinrThresholdDb[i]) cqi = i + 1;
  return cqi;
}

int cqi_from_spectral_efficiency(double se) {
  int cqi = 1;
  for (int i = 0; i < 15; ++i)
    if (se >= spectral_efficiency(kMcsTable[static_cast<std::size_t>(i)])) cqi = i + 1;
  return cqi;
}

Mcs mcs_from_sinr_db(float sinr_db) { return mcs_from_cqi(cqi_from_sinr_db(sinr_db)); }

}  // namespace phy::mimo
