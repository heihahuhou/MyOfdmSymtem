// phy/conformance/compare.h
// M6: compare a simulated BER/BLER curve against an external reference curve.
// Reference files are plain CSV (`snr_db,bler[,ber_theory]`); comments and headers are ignored.
#pragma once

#include <cmath>
#include <string>
#include <vector>

namespace phy::conformance {

struct CurvePoint {
  double snr_db = 0.0;
  double bler = 1.0;
};

struct CurveComparison {
  double ref_snr_db = 0.0;
  double sim_snr_db = 0.0;
  double gap_db = 0.0;      // sim_snr - ref_snr at the target BLER
  double max_bler_delta = 0.0;
  bool ok = false;
  std::string note;
};

bool load_curve_csv(const std::string& path, std::vector<CurvePoint>& out, std::string& err);
bool save_curve_csv(const std::string& path, const std::vector<CurvePoint>& curve);

// Log-linear interpolation in BLER (monotone curves only). Returns NaN when out of range.
double bler_at_snr(const std::vector<CurvePoint>& curve, double snr_db);
double snr_at_bler(const std::vector<CurvePoint>& curve, double target_bler);

CurveComparison compare_curves(const std::vector<CurvePoint>& sim, const std::vector<CurvePoint>& ref,
                               double target_bler, double tol_db);

// Single-point conformance anchor: 3GPP performance tables usually specify one
// SNR/BLER ceiling (e.g. 70% throughput) rather than a full curve. `ok` follows the
// threshold semantics (simulated BLER <= reference ceiling); `gap_db` is reported
// when the simulated curve brackets that BLER and is NaN otherwise.
struct AnchorComparison {
  double ref_snr_db = 0.0;
  double ref_bler = 0.0;
  double sim_bler = 0.0;
  double sim_snr_db = NAN;
  double gap_db = NAN;
  bool ok = false;
  std::string note;
};

AnchorComparison compare_anchor(const std::vector<CurvePoint>& sim, double ref_snr_db, double ref_bler,
                                double tol_db);

}  // namespace phy::conformance
