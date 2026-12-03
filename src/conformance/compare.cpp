#include "phy/conformance/compare.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>

namespace phy::conformance {

namespace {

double clamp_bler(double v) {
  if (v <= 0.0) return 1e-12;
  if (v >= 1.0) return 1.0 - 1e-12;
  return v;
}

}  // namespace

bool load_curve_csv(const std::string& path, std::vector<CurvePoint>& out, std::string& err) {
  std::ifstream f(path);
  if (!f) {
    err = "cannot open " + path;
    return false;
  }
  out.clear();
  std::string line;
  int line_no = 0;
  while (std::getline(f, line)) {
    ++line_no;
    if (line.empty() || line[0] == '#') continue;
    std::string first;
    {
      std::istringstream probe(line);
      std::getline(probe, first, ',');
    }
    if (first == "snr_db" || first == "SNR/dB" || first == "snr") continue;
    std::istringstream ss(line);
    std::string a, b;
    if (!std::getline(ss, a, ',') || !std::getline(ss, b, ',')) {
      err = path + ":" + std::to_string(line_no) + " malformed row";
      return false;
    }
    try {
      CurvePoint p;
      p.snr_db = std::stod(a);
      p.bler = std::stod(b);
      out.push_back(p);
    } catch (const std::exception&) {
      err = path + ":" + std::to_string(line_no) + " non-numeric value";
      return false;
    }
  }
  if (out.empty()) {
    err = path + ": no data rows";
    return false;
  }
  std::sort(out.begin(), out.end(), [](const CurvePoint& a, const CurvePoint& b) { return a.snr_db < b.snr_db; });
  return true;
}

bool save_curve_csv(const std::string& path, const std::vector<CurvePoint>& curve) {
  std::ofstream f(path);
  if (!f) return false;
  f << "# snr_db,bler\n";
  f << "snr_db,bler\n";
  for (const auto& p : curve) {
    char buf[96];
    std::snprintf(buf, sizeof(buf), "%.4f,%.8e\n", p.snr_db, clamp_bler(p.bler));
    f << buf;
  }
  return static_cast<bool>(f);
}

double bler_at_snr(const std::vector<CurvePoint>& curve, double snr_db) {
  if (curve.empty()) return NAN;
  if (snr_db <= curve.front().snr_db) return clamp_bler(curve.front().bler);
  if (snr_db >= curve.back().snr_db) return clamp_bler(curve.back().bler);
  for (std::size_t i = 1; i < curve.size(); ++i) {
    if (snr_db <= curve[i].snr_db) {
      const double x0 = curve[i - 1].snr_db, x1 = curve[i].snr_db;
      const double y0 = std::log10(clamp_bler(curve[i - 1].bler));
      const double y1 = std::log10(clamp_bler(curve[i].bler));
      const double t = (snr_db - x0) / (x1 - x0);
      return std::pow(10.0, y0 + t * (y1 - y0));
    }
  }
  return NAN;
}

double snr_at_bler(const std::vector<CurvePoint>& curve, double target_bler) {
  if (curve.empty() || !(target_bler > 0.0) || !(target_bler < 1.0)) return NAN;
  const double y = std::log10(target_bler);
  for (std::size_t i = 1; i < curve.size(); ++i) {
    const double y0 = std::log10(clamp_bler(curve[i - 1].bler));
    const double y1 = std::log10(clamp_bler(curve[i].bler));
    if ((y0 - y) * (y1 - y) <= 0.0 && std::fabs(y1 - y0) > 1e-12) {
      const double t = (y - y0) / (y1 - y0);
      return curve[i - 1].snr_db + t * (curve[i].snr_db - curve[i - 1].snr_db);
    }
  }
  return NAN;
}

CurveComparison compare_curves(const std::vector<CurvePoint>& sim, const std::vector<CurvePoint>& ref,
                               double target_bler, double tol_db) {
  CurveComparison out;
  out.ref_snr_db = snr_at_bler(ref, target_bler);
  out.sim_snr_db = snr_at_bler(sim, target_bler);
  if (std::isnan(out.ref_snr_db) || std::isnan(out.sim_snr_db)) {
    out.note = "target BLER not bracketed by one of the curves";
    return out;
  }
  out.gap_db = out.sim_snr_db - out.ref_snr_db;
  for (const auto& p : ref) {
    const double s = bler_at_snr(sim, p.snr_db);
    if (std::isfinite(s)) out.max_bler_delta = std::max(out.max_bler_delta, std::fabs(s - p.bler));
  }
  out.ok = std::fabs(out.gap_db) <= tol_db;
  out.note = out.ok ? "within tolerance" : "SNR gap exceeds tolerance";
  return out;
}

AnchorComparison compare_anchor(const std::vector<CurvePoint>& sim, double ref_snr_db, double ref_bler,
                                double tol_db) {
  AnchorComparison out;
  out.ref_snr_db = ref_snr_db;
  out.ref_bler = clamp_bler(ref_bler);
  out.sim_bler = bler_at_snr(sim, ref_snr_db);
  out.ok = std::isfinite(out.sim_bler) && out.sim_bler <= out.ref_bler;

  const double snr = snr_at_bler(sim, out.ref_bler);
  if (std::isfinite(snr)) {
    out.sim_snr_db = snr;
    out.gap_db = snr - ref_snr_db;
    out.note = std::fabs(out.gap_db) <= tol_db ? "BLER ceiling met; SNR gap within tolerance"
                                               : "BLER ceiling met; SNR gap exceeds tolerance";
  } else {
    out.note = out.ok ? "BLER ceiling met; SNR gap not bracketed" : "BLER ceiling missed";
  }
  return out;
}

}  // namespace phy::conformance
