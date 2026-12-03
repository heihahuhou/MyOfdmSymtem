// apps/phy_conformance.cpp
// M6 tool: compare a simulated BER/BLER curve (phy_sim JSON/CSV) with a reference CSV.
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "phy/common/json.h"
#include "phy/conformance/compare.h"

namespace {

void usage() {
  std::printf(
      "phy_conformance - compare simulated curve against a reference\n"
      "Usage: phy_conformance --sim <report.json|curve.csv> --ref <curve.csv>\n"
      "                       [--target <bler>] [--tol <db>] [--out <summary.json>]\n"
      "Default: target=0.1, tol=0.3 dB. Exit 0 = pass, 1 = fail, 2 = bad arguments.\n");
}

bool load_sim(const std::string& path, std::vector<phy::conformance::CurvePoint>& out, std::string& err) {
  if (path.size() >= 4 && path.substr(path.size() - 4) == ".csv")
    return phy::conformance::load_curve_csv(path, out, err);
  phy::json::Value v;
  if (!phy::json::load_file(path, v, err)) return false;
  const phy::json::Value& points = v["points"];
  if (!points.is_array()) {
    err = path + ": no points array";
    return false;
  }
  for (std::size_t i = 0; i < points.size(); ++i) {
    const auto& p = points.at(i);
    out.push_back({p["snr_db"].as_double(0.0), p["ber_sim"].as_double(1.0)});
  }
  if (out.empty()) {
    err = path + ": empty points array";
    return false;
  }
  return true;
}

}  // namespace

int main(int argc, char** argv) {
  std::string sim_path, ref_path, out_path;
  double target = 0.1, tol = 0.3;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "-h" || a == "--help") { usage(); return 0; }
    if (a == "--sim" && i + 1 < argc) sim_path = argv[++i];
    else if (a == "--ref" && i + 1 < argc) ref_path = argv[++i];
    else if (a == "--target" && i + 1 < argc) target = std::stod(argv[++i]);
    else if (a == "--tol" && i + 1 < argc) tol = std::stod(argv[++i]);
    else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
    else { std::cerr << "unknown/incomplete argument: " << a << "\n"; usage(); return 2; }
  }
  if (sim_path.empty() || ref_path.empty()) { usage(); return 2; }

  std::vector<phy::conformance::CurvePoint> sim, ref;
  std::string err;
  if (!load_sim(sim_path, sim, err) || !phy::conformance::load_curve_csv(ref_path, ref, err)) {
    std::cerr << err << "\n";
    return 2;
  }
  const auto cmp = phy::conformance::compare_curves(sim, ref, target, tol);
  std::printf("target BLER : %.6g\n", target);
  std::printf("reference   : %.2f dB @ target\n", cmp.ref_snr_db);
  std::printf("simulated   : %.2f dB @ target\n", cmp.sim_snr_db);
  std::printf("SNR gap     : %+.3f dB (tol %.3f dB)\n", cmp.gap_db, tol);
  std::printf("max BLER Δ  : %.3e\n", cmp.max_bler_delta);
  std::printf("result      : %s (%s)\n", cmp.ok ? "PASS" : "FAIL", cmp.note.c_str());

  if (!out_path.empty()) {
    phy::json::Value j = phy::json::Value::make_object();
    j.set("target_bler", phy::json::Value::make_number(target));
    j.set("tol_db", phy::json::Value::make_number(tol));
    j.set("ref_snr_db", phy::json::Value::make_number(cmp.ref_snr_db));
    j.set("sim_snr_db", phy::json::Value::make_number(cmp.sim_snr_db));
    j.set("gap_db", phy::json::Value::make_number(cmp.gap_db));
    j.set("max_bler_delta", phy::json::Value::make_number(cmp.max_bler_delta));
    j.set("ok", phy::json::Value::make_bool(cmp.ok));
    j.set("note", phy::json::Value::make_string(cmp.note));
    if (!phy::json::save_file(out_path, j)) {
      std::cerr << "cannot write " << out_path << "\n";
      return 2;
    }
  }
  return cmp.ok ? 0 : 1;
}
