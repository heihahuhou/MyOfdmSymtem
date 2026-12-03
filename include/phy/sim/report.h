// phy/sim/report.h
// Result export: CSV (replot/recompute), JSON (machine-readable summary), HTML (inline SVG chart, zero frontend dependency).
#pragma once

#include <cstdint>
#include <map>
#include <string>
#include <vector>

namespace phy::sim {

struct SweepPoint {
  float snr_db = 0.f;
  double ber_sim = 0.0;
  double ber_theory = 0.0;
  std::uint64_t errors = 0;
  std::uint64_t bits = 0;
};

struct SweepResult {
  std::string sim_type{"ofdm_awgn"};
  std::string name{"unnamed"};
  std::string qam{"16QAM"};
  int mu = 0;
  int n_fft = 0;
  int n_rb = 0;
  int n_sym = 0;
  std::vector<SweepPoint> points;
  double elapsed_s = 0.0;
  double throughput_mbps = 0.0;
  // Optional machine-readable extras (e.g. M5 rank/PMI/CQI, M6 conformance margins).
  std::map<std::string, double> metrics;
};

bool write_csv(const std::string& path, const SweepResult& r);
bool write_html(const std::string& path, const SweepResult& r);
std::string to_json(const SweepResult& r);
std::string console_table(const SweepResult& r);

}  // namespace phy::sim
