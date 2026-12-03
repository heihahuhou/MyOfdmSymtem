// apps/phy_sim.cpp
// PHYSim command-line entry point.
//
// Usage:
//   phy_sim --config configs/nr_cpofdm_awgn_16qam.json --out results
//   phy_sim --sim pdsch_tdl --qam qpsk --mu 1 --rb 52 --snr 0:20:2 --channel epa
//
// Sim types (M0/M1): "ofdm_awgn" (ideal AWGN link) and "pdsch_tdl" (DM-RS + fading + LS/MMSE).
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>

#include "phy/common/json.h"
#include "phy/common/mathx.h"
#include "phy/sim/link_ofdm_awgn.h"
#include "phy/sim/link_pdsch.h"
#include "phy/sim/link_pdsch_coded.h"
#include "phy/sim/link_pdsch_mimo.h"
#include "phy/sim/link_pdcch.h"
#include "phy/sim/link_lte_pdsch.h"
#include "phy/sim/link_lte_pusch.h"
#include "phy/sim/link_lte_pdcch.h"
#include "phy/sim/link_pbch.h"
#include "phy/sim/link_phich.h"
#include "phy/sim/link_ssb.h"

namespace fs = std::filesystem;
using namespace phy;

namespace {

constexpr const char* kVersion = "1.1.0 (M5/M6 upgrades: DM-RS CSI, Type I codebook, FRC anchors)";

void print_usage() {
  std::printf(
      "PHYSim - 3GPP LTE/NR physical-layer link-level simulator\n"
      "version: %s\n\n"
      "Usage: phy_sim [options]\n\n"
      "Options:\n"
      "  --config <file>       read a JSON config (CLI options override it)\n"
      "  --out <dir>           output directory (default: results)\n"
      "  --sim <name>          sim type: ofdm_awgn | pdsch_tdl | pdsch_coded | ssb_search |\n"
      "                        ssb_full | pdcch | lte_pdsch | lte_pusch | lte_pdcch | phich |\n"
      "                        pbch | pdsch_mimo\n"
      "                        (default: ofdm_awgn)\n"
      "  --name <str>          run name (determines output file names)\n"
      "  --qam <qpsk|16qam|64qam|256qam>\n"
      "  --mu <0..4>           numerology index (15/30/60/120/240 kHz)\n"
      "  --rb <n>              number of occupied resource blocks\n"
      "  --fft <n>             FFT size; 0 = auto (next power of two of 12*rb)\n"
      "  --sym <n>             OFDM symbols per slot (default 14)\n"
      "  --bit-order <block_i|interleaved>  bit-to-I/Q mapping order\n"
      "  --snr <start:stop:step>  SNR sweep range (dB)\n"
      "  --max-bits <n>        max bits per SNR point\n"
      "  --seed <n>            RNG seed\n"
      "  --rnti <n>            scrambling n_RNTI\n"
      "  --channel <name>      (pdsch_tdl) awgn|epa|eva|etu|tdl_a\n"
      "  --doppler <hz>        (pdsch_tdl) Doppler frequency\n"
      "  --ds <ns>             (pdsch_tdl) delay spread for tdl_a\n"
      "  --dmrs-l0 <n>         (pdsch_tdl/pdsch_mimo) DM-RS symbol index\n"
      "  --csi <dmrs|ideal>    (pdsch_mimo) non-ideal DM-RS estimate vs reference ideal CSI\n"
      "  --n-id <n>            (pdsch_mimo) DM-RS scrambling identity\n"
      "  --n-tx <n> --n-rx <n> --layers <n>  (pdsch_mimo) antenna/layer counts\n"
      "  --pmi <n>             (pdsch_mimo) precoder index; -1 = auto\n"
      "  --amc <0|1>           (pdsch_mimo) CQI-driven MCS adaptation\n"
      "  --sir-db <db>         (pdsch_mimo) interference level; >=90 disables\n"
      "  --tx-power-db <db>    (pdsch_mimo) scalar TX power control\n"
      "  --phich-ng <1/6|1/2|1|2>  (phich) PHICH resource factor Ng\n"
      "  --info                print build/platform info and exit\n"
      "  -h, --help            show this help\n",
      kVersion);
}

void apply_ofdm_json(sim::LinkConfig& cfg, const json::Value& v) {
  if (v.has("name")) cfg.name = v["name"].as_string(cfg.name);

  const json::Value& ofdm = v["ofdm"];
  if (ofdm.has("mu")) cfg.ofdm.mu = ofdm["mu"].as_int(cfg.ofdm.mu);
  if (ofdm.has("n_rb")) cfg.ofdm.n_rb = ofdm["n_rb"].as_int(cfg.ofdm.n_rb);
  if (ofdm.has("n_fft")) cfg.ofdm.n_fft = ofdm["n_fft"].as_int(cfg.ofdm.n_fft);
  if (ofdm.has("n_sym")) cfg.ofdm.n_sym = ofdm["n_sym"].as_int(cfg.ofdm.n_sym);
  if (ofdm.has("extended_cp")) cfg.ofdm.extended_cp = ofdm["extended_cp"].as_bool(cfg.ofdm.extended_cp);

  const json::Value& mod = v["modulation"];
  if (mod.has("qam")) cfg.qam = nr::qam_from_string(mod["qam"].as_string("16qam"));
  if (mod.has("bit_order")) {
    const std::string s = mod["bit_order"].as_string("interleaved");
    cfg.bit_order = (s == "block_i") ? nr::BitOrder::kBlockI : nr::BitOrder::kInterleaved;
  }

  const json::Value& sw = v["sweep"];
  if (sw.has("snr_start_db")) cfg.snr_start_db = static_cast<float>(sw["snr_start_db"].as_double(cfg.snr_start_db));
  if (sw.has("snr_stop_db")) cfg.snr_stop_db = static_cast<float>(sw["snr_stop_db"].as_double(cfg.snr_stop_db));
  if (sw.has("snr_step_db")) cfg.snr_step_db = static_cast<float>(sw["snr_step_db"].as_double(cfg.snr_step_db));

  const json::Value& stop = v["stop"];
  if (stop.has("target_errors")) cfg.target_errors = stop["target_errors"].as_double(cfg.target_errors);
  if (stop.has("max_bits")) cfg.max_bits = static_cast<std::uint64_t>(stop["max_bits"].as_double(double(cfg.max_bits)));
  if (stop.has("min_slots")) cfg.min_slots = stop["min_slots"].as_int(cfg.min_slots);

  if (v.has("seed")) cfg.seed = static_cast<std::uint64_t>(v["seed"].as_double(double(cfg.seed)));
  if (v.has("rnti")) cfg.rnti = static_cast<std::uint32_t>(v["rnti"].as_int(static_cast<int>(cfg.rnti)));
  if (v.has("threads")) cfg.n_threads = v["threads"].as_int(cfg.n_threads);
}

void apply_pdsch_json(sim::PdschTdlConfig& cfg, const json::Value& v) {
  apply_ofdm_json(cfg, v);
  const json::Value& ch = v["channel"];
  if (ch.has("type")) cfg.channel = ch["type"].as_string(cfg.channel);
  if (ch.has("doppler_hz")) cfg.doppler_hz = ch["doppler_hz"].as_double(cfg.doppler_hz);
  if (ch.has("delay_spread_ns")) cfg.delay_spread_ns = ch["delay_spread_ns"].as_double(cfg.delay_spread_ns);
  if (ch.has("fade_mode")) cfg.fade_mode = ch["fade_mode"].as_string(cfg.fade_mode);
  if (v.has("dmrs_l0")) cfg.dmrs_l0 = v["dmrs_l0"].as_int(cfg.dmrs_l0);
  if (v.has("est_smooth")) cfg.est_smooth = v["est_smooth"].as_int(cfg.est_smooth);
}

bool apply_cli(sim::LinkConfig& cfg, const std::map<std::string, std::string>& kv, std::string& out_dir,
               std::string& err) {
  for (const auto& [k, val] : kv) {
    try {
      if (k == "qam") cfg.qam = nr::qam_from_string(val);
      else if (k == "mu") cfg.ofdm.mu = std::stoi(val);
      else if (k == "rb") cfg.ofdm.n_rb = std::stoi(val);
      else if (k == "fft") cfg.ofdm.n_fft = std::stoi(val);
      else if (k == "sym") cfg.ofdm.n_sym = std::stoi(val);
      else if (k == "max-bits") cfg.max_bits = std::stoull(val);
      else if (k == "min-slots") cfg.min_slots = std::stoi(val);
      else if (k == "seed") cfg.seed = std::stoull(val);
      else if (k == "threads") cfg.n_threads = std::stoi(val);
      else if (k == "rnti") cfg.rnti = static_cast<std::uint32_t>(std::stoul(val));
      else if (k == "name") cfg.name = val;
      else if (k == "out") out_dir = val;
      else if (k == "bit-order") cfg.bit_order = (val == "block_i") ? nr::BitOrder::kBlockI : nr::BitOrder::kInterleaved;
      else if (k == "snr") {
        float a = 0, b = 0, c = 0;
        if (std::sscanf(val.c_str(), "%f:%f:%f", &a, &b, &c) != 3) throw std::runtime_error("bad --snr format");
        cfg.snr_start_db = a;
        cfg.snr_stop_db = b;
        cfg.snr_step_db = c;
      } else if (k == "config" || k == "sim" || k == "channel" || k == "doppler" || k == "ds" || k == "dmrs-l0" ||
                 k == "fade-mode" || k == "est-smooth" || k == "code-rate" || k == "ldpc-iter" || k == "max-retx" ||
                 k == "transform-precoding" || k == "ncellid" || k == "ibar-ssb" || k == "Lssb" || k == "dci-len" ||
                 k == "al" || k == "pdcch-sym" || k == "tbs" || k == "phich-ng" || k == "n-tx" || k == "n-rx" ||
                 k == "layers" || k == "pmi" || k == "amc" || k == "sir-db" || k == "tx-power-db" ||
                 k == "csi" || k == "n-id") {
        // handled elsewhere (apply_pdsch_cli / main)
      } else {
        err = "unknown option --" + k;
        return false;
      }
    } catch (const std::exception& e) {
      err = std::string("bad value for --") + k + ": " + e.what();
      return false;
    }
  }
  return true;
}

// Applies the pdsch_tdl-specific CLI options after the common ones.
void apply_pdsch_cli(sim::PdschTdlConfig& cfg, const std::map<std::string, std::string>& kv) {
  if (const auto it = kv.find("channel"); it != kv.end()) cfg.channel = it->second;
  if (const auto it = kv.find("doppler"); it != kv.end()) cfg.doppler_hz = std::stod(it->second);
  if (const auto it = kv.find("ds"); it != kv.end()) cfg.delay_spread_ns = std::stod(it->second);
  if (const auto it = kv.find("dmrs-l0"); it != kv.end()) cfg.dmrs_l0 = std::stoi(it->second);
  if (const auto it = kv.find("fade-mode"); it != kv.end()) cfg.fade_mode = it->second;
  if (const auto it = kv.find("est-smooth"); it != kv.end()) cfg.est_smooth = std::stoi(it->second);
}

void finalize_common(sim::LinkConfig& cfg) {
  if (cfg.ofdm.n_fft <= 0) cfg.ofdm.n_fft = static_cast<int>(math::next_pow2(static_cast<std::size_t>(cfg.ofdm.n_rb * 12)));
}

bool write_outputs(const std::string& out_dir, const sim::SweepResult& res) {
  std::error_code ec;
  fs::create_directories(out_dir, ec);
  if (ec) {
    std::cerr << "cannot create output dir " << out_dir << ": " << ec.message() << "\n";
    return false;
  }
  const std::string base = (fs::path(out_dir) / res.name).string();
  const std::string csv_path = base + ".csv";
  const std::string html_path = base + ".html";
  const std::string json_path = base + ".json";
  bool ok = true;
  if (!sim::write_csv(csv_path, res)) { std::cerr << "failed to write " << csv_path << "\n"; ok = false; }
  if (!sim::write_html(html_path, res)) { std::cerr << "failed to write " << html_path << "\n"; ok = false; }
  std::FILE* f = std::fopen(json_path.c_str(), "wb");
  if (f) {
    const std::string s = sim::to_json(res);
    std::fwrite(s.data(), 1, s.size(), f);
    std::fclose(f);
  } else {
    std::cerr << "failed to write " << json_path << "\n";
    ok = false;
  }
  std::printf("outputs: %s\n         %s\n         %s\n", csv_path.c_str(), html_path.c_str(), json_path.c_str());
  return ok;
}

}  // namespace

int main(int argc, char** argv) {
  std::string sim_type = "ofdm_awgn";
  std::string out_dir = "results";
  std::string config_path;
  std::map<std::string, std::string> kv;

  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    if (a == "-h" || a == "--help") { print_usage(); return 0; }
    if (a == "--info") {
      std::printf("PHYSim %s\n", kVersion);
      std::printf("build: %s %s, C++%ld\n", __DATE__, __TIME__, static_cast<long>(__cplusplus / 100));
#ifdef __AVX2__
      std::printf("simd: AVX2\n");
#else
      std::printf("simd: scalar\n");
#endif
#ifdef _OPENMP
      std::printf("openmp: enabled\n");
#else
      std::printf("openmp: disabled\n");
#endif
      return 0;
    }
    if (a.rfind("--", 0) != 0) {
      std::fprintf(stderr, "unknown argument: %s\n", a.c_str());
      return 2;
    }
    std::string key = a.substr(2);
    std::string val;
    const auto eq = key.find('=');
    if (eq != std::string::npos) {
      val = key.substr(eq + 1);
      key = key.substr(0, eq);
    } else {
      if (i + 1 >= argc) { std::fprintf(stderr, "option --%s needs a value\n", key.c_str()); return 2; }
      val = argv[++i];
    }
    if (key == "config") config_path = val;
    else if (key == "sim") sim_type = val;
    else kv[key] = val;
  }

  if (sim_type == "ofdm_awgn") {
    sim::OfdmAwgnConfig cfg;
    cfg.ofdm.n_fft = 0;
    cfg.ofdm.mu = 1;
    cfg.ofdm.n_rb = 52;
    cfg.ofdm.n_sym = 14;

    if (!config_path.empty()) {
      json::Value v;
      std::string err;
      if (!json::load_file(config_path, v, err)) { std::cerr << err << "\n"; return 1; }
      try { apply_ofdm_json(cfg, v); } catch (const std::exception& e) { std::cerr << "config error: " << e.what() << "\n"; return 1; }
    }
    std::string err;
    if (!apply_cli(cfg, kv, out_dir, err)) { std::cerr << err << "\n"; return 2; }
    finalize_common(cfg);
    if (cfg.ofdm.occupied_sc() > cfg.ofdm.n_fft) { std::cerr << "occupied subcarriers exceed FFT size\n"; return 1; }

    std::printf("PHYSim %s\n", kVersion);
    std::printf("link  : %s\nwave  : CP-OFDM, mu=%d (%.0f kHz), n_fft=%d, n_rb=%d, n_sym=%d\n", cfg.name.c_str(),
                cfg.ofdm.mu, cfg.ofdm.scs_khz(), cfg.ofdm.n_fft, cfg.ofdm.n_rb, cfg.ofdm.n_sym);
    std::printf("mod   : %s, bits/slot=%llu\n", nr::qam_to_string(cfg.qam),
                static_cast<unsigned long long>(sim::slot_bits(cfg)));
    std::printf("sweep : SNR %.1f..%.1f dB step %.1f\n\n", cfg.snr_start_db, cfg.snr_stop_db, cfg.snr_step_db);

    sim::SweepResult res;
    try { res = sim::run_ofdm_awgn_sweep(cfg, true); }
    catch (const std::exception& e) { std::cerr << "simulation failed: " << e.what() << "\n"; return 1; }
    std::printf("\n%s", sim::console_table(res).c_str());
    std::printf("\nelapsed %.2f s, throughput %.1f Mbps\n", res.elapsed_s, res.throughput_mbps);
    return write_outputs(out_dir, res) ? 0 : 1;
  }

  if (sim_type == "pdsch_tdl") {
    sim::PdschTdlConfig cfg;
    cfg.ofdm.n_fft = 0;
    cfg.ofdm.mu = 1;
    cfg.ofdm.n_rb = 52;
    cfg.ofdm.n_sym = 14;

    if (!config_path.empty()) {
      json::Value v;
      std::string err;
      if (!json::load_file(config_path, v, err)) { std::cerr << err << "\n"; return 1; }
      try { apply_pdsch_json(cfg, v); } catch (const std::exception& e) { std::cerr << "config error: " << e.what() << "\n"; return 1; }
    }
    std::string err;
    if (!apply_cli(cfg, kv, out_dir, err)) { std::cerr << err << "\n"; return 2; }
    apply_pdsch_cli(cfg, kv);
    finalize_common(cfg);
    if (cfg.ofdm.occupied_sc() > cfg.ofdm.n_fft) { std::cerr << "occupied subcarriers exceed FFT size\n"; return 1; }

    std::printf("PHYSim %s\n", kVersion);
    std::printf("link  : %s\nwave  : CP-OFDM, mu=%d (%.0f kHz), n_fft=%d, n_rb=%d, n_sym=%d\n", cfg.name.c_str(),
                cfg.ofdm.mu, cfg.ofdm.scs_khz(), cfg.ofdm.n_fft, cfg.ofdm.n_rb, cfg.ofdm.n_sym);
    std::printf("mod   : %s, channel=%s (doppler %.1f Hz, ds %.0f ns), dmrs_l0=%d, bits/slot=%llu\n",
                nr::qam_to_string(cfg.qam), cfg.channel.c_str(), cfg.doppler_hz, cfg.delay_spread_ns, cfg.dmrs_l0,
                static_cast<unsigned long long>(sim::pdsch_slot_bits(cfg)));
    std::printf("sweep : SNR %.1f..%.1f dB step %.1f\n\n", cfg.snr_start_db, cfg.snr_stop_db, cfg.snr_step_db);

    sim::SweepResult res;
    try { res = sim::run_pdsch_tdl_sweep(cfg, true); }
    catch (const std::exception& e) { std::cerr << "simulation failed: " << e.what() << "\n"; return 1; }
    std::printf("\n%s", sim::console_table(res).c_str());
    std::printf("\nelapsed %.2f s, throughput %.1f Mbps\n", res.elapsed_s, res.throughput_mbps);
    return write_outputs(out_dir, res) ? 0 : 1;
  }

  if (sim_type == "pdsch_coded") {
    sim::PdschCodedConfig cfg;
    cfg.ofdm.n_fft = 0;
    cfg.ofdm.mu = 1;
    cfg.ofdm.n_rb = 52;
    cfg.ofdm.n_sym = 14;

    if (!config_path.empty()) {
      json::Value v;
      std::string err;
      if (!json::load_file(config_path, v, err)) { std::cerr << err << "\n"; return 1; }
      try {
        apply_ofdm_json(cfg, v);
        const json::Value& ch = v["channel"];
        if (ch.has("type")) cfg.channel = ch["type"].as_string(cfg.channel);
        if (ch.has("doppler_hz")) cfg.doppler_hz = ch["doppler_hz"].as_double(cfg.doppler_hz);
        if (ch.has("delay_spread_ns")) cfg.delay_spread_ns = ch["delay_spread_ns"].as_double(cfg.delay_spread_ns);
        if (v.has("dmrs_l0")) cfg.dmrs_l0 = v["dmrs_l0"].as_int(cfg.dmrs_l0);
        if (v.has("est_smooth")) cfg.est_smooth = v["est_smooth"].as_int(cfg.est_smooth);
        if (v.has("code_rate")) cfg.code_rate = v["code_rate"].as_double(cfg.code_rate);
        if (v.has("ldpc_iter")) cfg.ldpc_iter = v["ldpc_iter"].as_int(cfg.ldpc_iter);
        if (v.has("max_retx")) cfg.max_retx = v["max_retx"].as_int(cfg.max_retx);
        if (v.has("transform_precoding")) cfg.transform_precoding = v["transform_precoding"].as_bool(cfg.transform_precoding);
      } catch (const std::exception& e) { std::cerr << "config error: " << e.what() << "\n"; return 1; }
    }
    std::string err;
    if (!apply_cli(cfg, kv, out_dir, err)) { std::cerr << err << "\n"; return 2; }
    if (const auto it = kv.find("channel"); it != kv.end()) cfg.channel = it->second;
    if (const auto it = kv.find("doppler"); it != kv.end()) cfg.doppler_hz = std::stod(it->second);
    if (const auto it = kv.find("ds"); it != kv.end()) cfg.delay_spread_ns = std::stod(it->second);
    if (const auto it = kv.find("dmrs-l0"); it != kv.end()) cfg.dmrs_l0 = std::stoi(it->second);
    if (const auto it = kv.find("est-smooth"); it != kv.end()) cfg.est_smooth = std::stoi(it->second);
    if (const auto it = kv.find("code-rate"); it != kv.end()) cfg.code_rate = std::stod(it->second);
    if (const auto it = kv.find("ldpc-iter"); it != kv.end()) cfg.ldpc_iter = std::stoi(it->second);
    if (const auto it = kv.find("max-retx"); it != kv.end()) cfg.max_retx = std::stoi(it->second);
    if (const auto it = kv.find("transform-precoding"); it != kv.end())
      cfg.transform_precoding = (it->second == "1" || it->second == "on" || it->second == "true");
    finalize_common(cfg);
    if (cfg.ofdm.occupied_sc() > cfg.ofdm.n_fft) { std::cerr << "occupied subcarriers exceed FFT size\n"; return 1; }

    std::printf("PHYSim %s\n", kVersion);
    std::printf("link  : %s\nwave  : CP-OFDM, mu=%d (%.0f kHz), n_fft=%d, n_rb=%d, n_sym=%d\n", cfg.name.c_str(),
                cfg.ofdm.mu, cfg.ofdm.scs_khz(), cfg.ofdm.n_fft, cfg.ofdm.n_rb, cfg.ofdm.n_sym);
    std::printf("mod   : %s, code_rate=%.2f, channel=%s (doppler %.1f Hz, ds %.0f ns), dmrs_l0=%d\n",
                nr::qam_to_string(cfg.qam), cfg.code_rate, cfg.channel.c_str(), cfg.doppler_hz, cfg.delay_spread_ns,
                cfg.dmrs_l0);
    std::printf("sweep : SNR %.1f..%.1f dB step %.1f, min_slots=%d\n\n", cfg.snr_start_db, cfg.snr_stop_db,
                cfg.snr_step_db, cfg.min_slots);

    sim::SweepResult res;
    try { res = sim::run_pdsch_coded_sweep(cfg, true); }
    catch (const std::exception& e) { std::cerr << "simulation failed: " << e.what() << "\n"; return 1; }
    std::printf("\n%s", sim::console_table(res).c_str());
    std::printf("\nelapsed %.2f s\n", res.elapsed_s);
    return write_outputs(out_dir, res) ? 0 : 1;
  }

  if (sim_type == "pdsch_mimo") {
    sim::PdschMimoConfig cfg;
    cfg.name = "nr_pdsch_mimo_2x2";
    cfg.ofdm.n_fft = 0;
    cfg.ofdm.mu = 1;
    cfg.ofdm.n_rb = 25;
    cfg.ofdm.n_sym = 14;
    cfg.qam = nr::Qam::kQPSK;
    cfg.code_rate = 0.5;
    cfg.n_tx = 2;
    cfg.n_rx = 2;
    cfg.n_layers = 2;
    cfg.min_slots = 200;

    if (!config_path.empty()) {
      json::Value v;
      std::string err;
      if (!json::load_file(config_path, v, err)) { std::cerr << err << "\n"; return 1; }
      try {
        apply_ofdm_json(cfg, v);
        if (v.has("code_rate")) cfg.code_rate = v["code_rate"].as_double(cfg.code_rate);
        const json::Value& m = v["mimo"];
        if (m.has("n_tx")) cfg.n_tx = m["n_tx"].as_int(cfg.n_tx);
        if (m.has("n_rx")) cfg.n_rx = m["n_rx"].as_int(cfg.n_rx);
        if (m.has("layers")) cfg.n_layers = m["layers"].as_int(cfg.n_layers);
        if (m.has("pmi")) cfg.pmi = m["pmi"].as_int(cfg.pmi);
        if (m.has("amc")) cfg.amc = m["amc"].as_bool(cfg.amc);
        if (m.has("sir_db")) cfg.sir_db = static_cast<float>(m["sir_db"].as_double(cfg.sir_db));
        if (m.has("tx_power_db")) cfg.tx_power_db = static_cast<float>(m["tx_power_db"].as_double(cfg.tx_power_db));
        if (m.has("channel")) cfg.channel = m["channel"].as_string(cfg.channel);
        if (m.has("dmrs_l0")) cfg.dmrs_l0 = m["dmrs_l0"].as_int(cfg.dmrs_l0);
        if (m.has("csi")) cfg.csi = m["csi"].as_string(cfg.csi);
        if (m.has("n_id")) cfg.n_id = m["n_id"].as_int(cfg.n_id);
        if (m.has("ldpc_iter")) cfg.ldpc_iter = m["ldpc_iter"].as_int(cfg.ldpc_iter);
      } catch (const std::exception& e) { std::cerr << "config error: " << e.what() << "\n"; return 1; }
    }
    std::string err;
    if (!apply_cli(cfg, kv, out_dir, err)) { std::cerr << err << "\n"; return 2; }
    if (const auto it = kv.find("n-tx"); it != kv.end()) cfg.n_tx = std::stoi(it->second);
    if (const auto it = kv.find("n-rx"); it != kv.end()) cfg.n_rx = std::stoi(it->second);
    if (const auto it = kv.find("layers"); it != kv.end()) cfg.n_layers = std::stoi(it->second);
    if (const auto it = kv.find("pmi"); it != kv.end()) cfg.pmi = std::stoi(it->second);
    if (const auto it = kv.find("amc"); it != kv.end())
      cfg.amc = (it->second == "1" || it->second == "on" || it->second == "true");
    if (const auto it = kv.find("sir-db"); it != kv.end()) cfg.sir_db = static_cast<float>(std::stod(it->second));
    if (const auto it = kv.find("tx-power-db"); it != kv.end())
      cfg.tx_power_db = static_cast<float>(std::stod(it->second));
    if (const auto it = kv.find("code-rate"); it != kv.end()) cfg.code_rate = std::stod(it->second);
    if (const auto it = kv.find("channel"); it != kv.end()) cfg.channel = it->second;
    if (const auto it = kv.find("dmrs-l0"); it != kv.end()) cfg.dmrs_l0 = std::stoi(it->second);
    if (const auto it = kv.find("csi"); it != kv.end()) cfg.csi = it->second;
    if (const auto it = kv.find("n-id"); it != kv.end()) cfg.n_id = std::stoi(it->second);
    if (const auto it = kv.find("ldpc-iter"); it != kv.end()) cfg.ldpc_iter = std::stoi(it->second);
    finalize_common(cfg);

    std::printf("PHYSim %s\n", kVersion);
    std::printf("link  : %s\nwave  : CP-OFDM, mu=%d (%.0f kHz), n_fft=%d, n_rb=%d, n_sym=%d\n", cfg.name.c_str(),
                cfg.ofdm.mu, cfg.ofdm.scs_khz(), cfg.ofdm.n_fft, cfg.ofdm.n_rb, cfg.ofdm.n_sym);
    std::printf("mimo  : %dTx%dRx, layers=%d, pmi=%d, amc=%d, channel=%s, csi=%s, sir=%.1f dB, tx_power=%.1f dB\n",
                cfg.n_tx, cfg.n_rx, cfg.n_layers, cfg.pmi, cfg.amc ? 1 : 0, cfg.channel.c_str(), cfg.csi.c_str(),
                cfg.sir_db, cfg.tx_power_db);
    std::printf("sweep : SNR %.1f..%.1f dB step %.1f, min_slots=%d\n\n", cfg.snr_start_db, cfg.snr_stop_db,
                cfg.snr_step_db, cfg.min_slots);

    sim::SweepResult res;
    try { res = sim::run_pdsch_mimo_sweep(cfg, true); }
    catch (const std::exception& e) { std::cerr << "simulation failed: " << e.what() << "\n"; return 1; }
    std::printf("\n%s", sim::console_table(res).c_str());
    if (res.metrics.count("cqi"))
      std::printf("\nCSI   : CQI=%d, Qm=%d, R=%.2f, SE=%.2f bps/Hz\n", static_cast<int>(res.metrics["cqi"]),
                  static_cast<int>(res.metrics["mcs_qam_bits"]), res.metrics["code_rate"],
                  res.metrics["spectral_efficiency"]);
    if (res.metrics.count("dmrs_mse"))
      std::printf("CSI   : channel MSE=%.5f (dmrs=%d)\n", res.metrics["dmrs_mse"],
                  static_cast<int>(res.metrics["dmrs_csi"]));
    std::printf("elapsed %.2f s\n", res.elapsed_s);
    return write_outputs(out_dir, res) ? 0 : 1;
  }

  if (sim_type == "ssb_search") {
    sim::SsbSearchConfig cfg;
    cfg.ofdm.n_fft = 0;
    cfg.ofdm.mu = 1;
    cfg.ofdm.n_rb = 20;
    cfg.ofdm.n_sym = 4;
    cfg.min_slots = 200;

    if (!config_path.empty()) {
      json::Value v;
      std::string err;
      if (!json::load_file(config_path, v, err)) { std::cerr << err << "\n"; return 1; }
      try {
        apply_ofdm_json(cfg, v);
        const json::Value& ch = v["channel"];
        if (ch.has("type")) cfg.channel = ch["type"].as_string(cfg.channel);
        if (ch.has("doppler_hz")) cfg.doppler_hz = ch["doppler_hz"].as_double(cfg.doppler_hz);
        if (ch.has("delay_spread_ns")) cfg.delay_spread_ns = ch["delay_spread_ns"].as_double(cfg.delay_spread_ns);
        if (v.has("ncellid")) cfg.true_ncellid = v["ncellid"].as_int(cfg.true_ncellid);
      } catch (const std::exception& e) { std::cerr << "config error: " << e.what() << "\n"; return 1; }
    }
    std::string err;
    if (!apply_cli(cfg, kv, out_dir, err)) { std::cerr << err << "\n"; return 2; }
    if (const auto it = kv.find("channel"); it != kv.end()) cfg.channel = it->second;
    if (const auto it = kv.find("doppler"); it != kv.end()) cfg.doppler_hz = std::stod(it->second);
    if (const auto it = kv.find("ds"); it != kv.end()) cfg.delay_spread_ns = std::stod(it->second);
    if (const auto it = kv.find("ncellid"); it != kv.end()) cfg.true_ncellid = std::stoi(it->second);
    finalize_common(cfg);

    std::printf("PHYSim %s\n", kVersion);
    std::printf("link  : %s\nwave  : CP-OFDM, mu=%d (%.0f kHz), n_fft=%d, n_rb=%d, n_sym=%d\n", cfg.name.c_str(),
                cfg.ofdm.mu, cfg.ofdm.scs_khz(), cfg.ofdm.n_fft, cfg.ofdm.n_rb, cfg.ofdm.n_sym);
    std::printf("ssb   : ncellid=%d, channel=%s (doppler %.1f Hz, ds %.0f ns)\n", cfg.true_ncellid,
                cfg.channel.c_str(), cfg.doppler_hz, cfg.delay_spread_ns);
    std::printf("sweep : SNR %.1f..%.1f dB step %.1f, trials/pt=%d\n\n", cfg.snr_start_db, cfg.snr_stop_db,
                cfg.snr_step_db, cfg.min_slots);

    sim::SweepResult res;
    try { res = sim::run_ssb_search_sweep(cfg, true); }
    catch (const std::exception& e) { std::cerr << "simulation failed: " << e.what() << "\n"; return 1; }
    std::printf("\n%s", sim::console_table(res).c_str());
    std::printf("\nelapsed %.2f s\n", res.elapsed_s);
    return write_outputs(out_dir, res) ? 0 : 1;
  }

  if (sim_type == "ssb_full") {
    sim::SsbFullConfig cfg;
    cfg.ofdm.n_fft = 0;
    cfg.ofdm.mu = 1;
    cfg.ofdm.n_rb = 20;
    cfg.ofdm.n_sym = 4;
    cfg.min_slots = 200;

    if (!config_path.empty()) {
      json::Value v;
      std::string err;
      if (!json::load_file(config_path, v, err)) { std::cerr << err << "\n"; return 1; }
      try {
        apply_ofdm_json(cfg, v);
        const json::Value& ch = v["channel"];
        if (ch.has("type")) cfg.channel = ch["type"].as_string(cfg.channel);
        if (ch.has("doppler_hz")) cfg.doppler_hz = ch["doppler_hz"].as_double(cfg.doppler_hz);
        if (ch.has("delay_spread_ns")) cfg.delay_spread_ns = ch["delay_spread_ns"].as_double(cfg.delay_spread_ns);
        if (v.has("ncellid")) cfg.ncellid = v["ncellid"].as_int(cfg.ncellid);
        if (v.has("ibar_ssb")) cfg.ibar_ssb = v["ibar_ssb"].as_int(cfg.ibar_ssb);
        if (v.has("sfn")) cfg.sfn = v["sfn"].as_int(cfg.sfn);
        if (v.has("Lssb")) cfg.Lssb = v["Lssb"].as_int(cfg.Lssb);
        if (v.has("kssb")) cfg.kssb = v["kssb"].as_int(cfg.kssb);
      } catch (const std::exception& e) { std::cerr << "config error: " << e.what() << "\n"; return 1; }
    }
    std::string err;
    if (!apply_cli(cfg, kv, out_dir, err)) { std::cerr << err << "\n"; return 2; }
    if (const auto it = kv.find("channel"); it != kv.end()) cfg.channel = it->second;
    if (const auto it = kv.find("doppler"); it != kv.end()) cfg.doppler_hz = std::stod(it->second);
    if (const auto it = kv.find("ds"); it != kv.end()) cfg.delay_spread_ns = std::stod(it->second);
    if (const auto it = kv.find("ncellid"); it != kv.end()) cfg.ncellid = std::stoi(it->second);
    if (const auto it = kv.find("ibar-ssb"); it != kv.end()) cfg.ibar_ssb = std::stoi(it->second);
    if (const auto it = kv.find("Lssb"); it != kv.end()) cfg.Lssb = std::stoi(it->second);
    finalize_common(cfg);

    std::printf("PHYSim %s\n", kVersion);
    std::printf("link  : %s\nwave  : CP-OFDM, mu=%d (%.0f kHz), n_fft=%d, n_rb=%d, n_sym=%d\n", cfg.name.c_str(),
                cfg.ofdm.mu, cfg.ofdm.scs_khz(), cfg.ofdm.n_fft, cfg.ofdm.n_rb, cfg.ofdm.n_sym);
    std::printf("ssb   : ncellid=%d, ibar_ssb=%d, Lssb=%d, kssb=%d, sfn=%d, channel=%s\n", cfg.ncellid, cfg.ibar_ssb,
                cfg.Lssb, cfg.kssb, cfg.sfn, cfg.channel.c_str());
    std::printf("sweep : SNR %.1f..%.1f dB step %.1f, trials/pt=%d\n\n", cfg.snr_start_db, cfg.snr_stop_db,
                cfg.snr_step_db, cfg.min_slots);

    sim::SweepResult res;
    try { res = sim::run_ssb_full_sweep(cfg, true); }
    catch (const std::exception& e) { std::cerr << "simulation failed: " << e.what() << "\n"; return 1; }
    std::printf("\n%s", sim::console_table(res).c_str());
    std::printf("\nelapsed %.2f s\n", res.elapsed_s);
    return write_outputs(out_dir, res) ? 0 : 1;
  }

  if (sim_type == "pdcch") {
    sim::PdcchConfig cfg;
    cfg.ofdm.n_fft = 0;
    cfg.ofdm.mu = 1;
    cfg.ofdm.n_rb = 24;
    cfg.ofdm.n_sym = 2;
    cfg.min_slots = 200;

    if (!config_path.empty()) {
      json::Value v;
      std::string err;
      if (!json::load_file(config_path, v, err)) { std::cerr << err << "\n"; return 1; }
      try {
        apply_ofdm_json(cfg, v);
        const json::Value& ch = v["channel"];
        if (ch.has("type")) cfg.channel = ch["type"].as_string(cfg.channel);
        if (ch.has("doppler_hz")) cfg.doppler_hz = ch["doppler_hz"].as_double(cfg.doppler_hz);
        if (ch.has("delay_spread_ns")) cfg.delay_spread_ns = ch["delay_spread_ns"].as_double(cfg.delay_spread_ns);
        if (v.has("ncellid")) cfg.ncellid = v["ncellid"].as_int(cfg.ncellid);
        if (v.has("dci_len")) cfg.dci_len = v["dci_len"].as_int(cfg.dci_len);
        if (v.has("true_al")) cfg.true_al = v["true_al"].as_int(cfg.true_al);
        if (v.has("cce_start")) cfg.cce_start = v["cce_start"].as_int(cfg.cce_start);
      } catch (const std::exception& e) { std::cerr << "config error: " << e.what() << "\n"; return 1; }
    }
    std::string err;
    if (!apply_cli(cfg, kv, out_dir, err)) { std::cerr << err << "\n"; return 2; }
    if (const auto it = kv.find("channel"); it != kv.end()) cfg.channel = it->second;
    if (const auto it = kv.find("doppler"); it != kv.end()) cfg.doppler_hz = std::stod(it->second);
    if (const auto it = kv.find("ds"); it != kv.end()) cfg.delay_spread_ns = std::stod(it->second);
    if (const auto it = kv.find("ncellid"); it != kv.end()) cfg.ncellid = std::stoi(it->second);
    if (const auto it = kv.find("dci-len"); it != kv.end()) cfg.dci_len = std::stoi(it->second);
    if (const auto it = kv.find("al"); it != kv.end()) cfg.true_al = std::stoi(it->second);
    finalize_common(cfg);

    std::printf("PHYSim %s\n", kVersion);
    std::printf("link  : %s\nwave  : CP-OFDM, mu=%d (%.0f kHz), n_fft=%d, n_rb=%d (CORESET), n_sym=%d\n", cfg.name.c_str(),
                cfg.ofdm.mu, cfg.ofdm.scs_khz(), cfg.ofdm.n_fft, cfg.ofdm.n_rb, cfg.ofdm.n_sym);
    std::printf("pdcch : ncellid=%d, rnti=%u, DCI=%d bits, true_AL=%d, channel=%s\n", cfg.ncellid, cfg.rnti,
                cfg.dci_len, cfg.true_al, cfg.channel.c_str());
    std::printf("sweep : SNR %.1f..%.1f dB step %.1f, trials/pt=%d\n\n", cfg.snr_start_db, cfg.snr_stop_db,
                cfg.snr_step_db, cfg.min_slots);

    sim::SweepResult res;
    try { res = sim::run_pdcch_sweep(cfg, true); }
    catch (const std::exception& e) { std::cerr << "simulation failed: " << e.what() << "\n"; return 1; }
    std::printf("\n%s", sim::console_table(res).c_str());
    std::printf("\nelapsed %.2f s\n", res.elapsed_s);
    return write_outputs(out_dir, res) ? 0 : 1;
  }

  if (sim_type == "lte_pdsch") {
    sim::LtePdschConfig cfg;
    cfg.ofdm.n_rb = 25;
    cfg.min_slots = 50;
    cfg.tbs = 2216;

    if (!config_path.empty()) {
      json::Value v;
      std::string err;
      if (!json::load_file(config_path, v, err)) { std::cerr << err << "\n"; return 1; }
      try {
        apply_ofdm_json(cfg, v);
        const json::Value& ch = v["channel"];
        if (ch.has("type")) cfg.channel = ch["type"].as_string(cfg.channel);
        if (ch.has("doppler_hz")) cfg.doppler_hz = ch["doppler_hz"].as_double(cfg.doppler_hz);
        if (ch.has("delay_spread_ns")) cfg.delay_spread_ns = ch["delay_spread_ns"].as_double(cfg.delay_spread_ns);
        if (v.has("n_cell_id")) cfg.n_cell_id = v["n_cell_id"].as_int(cfg.n_cell_id);
        if (v.has("n_pdcch_sym")) cfg.n_pdcch_sym = v["n_pdcch_sym"].as_int(cfg.n_pdcch_sym);
        if (v.has("tbs")) cfg.tbs = v["tbs"].as_int(cfg.tbs);
        if (v.has("max_iter")) cfg.max_iter = v["max_iter"].as_int(cfg.max_iter);
      } catch (const std::exception& e) { std::cerr << "config error: " << e.what() << "\n"; return 1; }
    }
    std::string err;
    if (!apply_cli(cfg, kv, out_dir, err)) { std::cerr << err << "\n"; return 2; }
    if (const auto it = kv.find("channel"); it != kv.end()) cfg.channel = it->second;
    if (const auto it = kv.find("doppler"); it != kv.end()) cfg.doppler_hz = std::stod(it->second);
    if (const auto it = kv.find("ds"); it != kv.end()) cfg.delay_spread_ns = std::stod(it->second);
    if (const auto it = kv.find("ncellid"); it != kv.end()) cfg.n_cell_id = std::stoi(it->second);
    if (const auto it = kv.find("pdcch-sym"); it != kv.end()) cfg.n_pdcch_sym = std::stoi(it->second);
    if (const auto it = kv.find("tbs"); it != kv.end()) cfg.tbs = std::stoi(it->second);
    finalize_common(cfg);

    std::printf("PHYSim %s\n", kVersion);
    std::printf("link  : %s\nwave  : LTE CP-OFDM, 15 kHz, n_fft=%d, n_rb=%d, n_sym=%d\n", cfg.name.c_str(),
                cfg.ofdm.n_rb, cfg.ofdm.n_rb, cfg.ofdm.n_sym);
    std::printf("pdsch : n_cell_id=%d, rnti=%u, TBS=%d, PDCCH=%d sym, qam=%s, channel=%s\n", cfg.n_cell_id,
                cfg.rnti, cfg.tbs, cfg.n_pdcch_sym, nr::qam_to_string(cfg.qam), cfg.channel.c_str());
    std::printf("sweep : SNR %.1f..%.1f dB step %.1f, trials/pt=%d\n\n", cfg.snr_start_db, cfg.snr_stop_db,
                cfg.snr_step_db, cfg.min_slots);

    sim::SweepResult res;
    try { res = sim::run_lte_pdsch_sweep(cfg, true); }
    catch (const std::exception& e) { std::cerr << "simulation failed: " << e.what() << "\n"; return 1; }
    std::printf("\n%s", sim::console_table(res).c_str());
    std::printf("\nelapsed %.2f s\n", res.elapsed_s);
    return write_outputs(out_dir, res) ? 0 : 1;
  }

  if (sim_type == "lte_pusch") {
    sim::LtePuschConfig cfg;
    cfg.ofdm.n_rb = 25;
    cfg.min_slots = 30;
    cfg.tbs = 2216;

    if (!config_path.empty()) {
      json::Value v;
      std::string err;
      if (!json::load_file(config_path, v, err)) { std::cerr << err << "\n"; return 1; }
      try {
        apply_ofdm_json(cfg, v);
        const json::Value& ch = v["channel"];
        if (ch.has("type")) cfg.channel = ch["type"].as_string(cfg.channel);
        if (ch.has("doppler_hz")) cfg.doppler_hz = ch["doppler_hz"].as_double(cfg.doppler_hz);
        if (ch.has("delay_spread_ns")) cfg.delay_spread_ns = ch["delay_spread_ns"].as_double(cfg.delay_spread_ns);
        if (v.has("n_cell_id")) cfg.n_cell_id = v["n_cell_id"].as_int(cfg.n_cell_id);
        if (v.has("cyclic_shift")) cfg.cyclic_shift = v["cyclic_shift"].as_int(cfg.cyclic_shift);
        if (v.has("tbs")) cfg.tbs = v["tbs"].as_int(cfg.tbs);
        if (v.has("max_iter")) cfg.max_iter = v["max_iter"].as_int(cfg.max_iter);
      } catch (const std::exception& e) { std::cerr << "config error: " << e.what() << "\n"; return 1; }
    }
    std::string err;
    if (!apply_cli(cfg, kv, out_dir, err)) { std::cerr << err << "\n"; return 2; }
    if (const auto it = kv.find("channel"); it != kv.end()) cfg.channel = it->second;
    if (const auto it = kv.find("doppler"); it != kv.end()) cfg.doppler_hz = std::stod(it->second);
    if (const auto it = kv.find("ds"); it != kv.end()) cfg.delay_spread_ns = std::stod(it->second);
    if (const auto it = kv.find("ncellid"); it != kv.end()) cfg.n_cell_id = std::stoi(it->second);
    if (const auto it = kv.find("tbs"); it != kv.end()) cfg.tbs = std::stoi(it->second);
    finalize_common(cfg);

    std::printf("PHYSim %s\n", kVersion);
    std::printf("link  : %s\nwave  : LTE SC-FDMA, 15 kHz, n_fft=%d, n_rb=%d, n_sym=%d\n", cfg.name.c_str(),
                cfg.ofdm.n_rb, cfg.ofdm.n_rb, cfg.ofdm.n_sym);
    std::printf("pusch : n_cell_id=%d, rnti=%u, TBS=%d, qam=%s, channel=%s\n", cfg.n_cell_id, cfg.rnti,
                cfg.tbs, nr::qam_to_string(cfg.qam), cfg.channel.c_str());
    std::printf("sweep : SNR %.1f..%.1f dB step %.1f, trials/pt=%d\n\n", cfg.snr_start_db, cfg.snr_stop_db,
                cfg.snr_step_db, cfg.min_slots);

    sim::SweepResult res;
    try { res = sim::run_lte_pusch_sweep(cfg, true); }
    catch (const std::exception& e) { std::cerr << "simulation failed: " << e.what() << "\n"; return 1; }
    std::printf("\n%s", sim::console_table(res).c_str());
    std::printf("\nelapsed %.2f s\n", res.elapsed_s);
    return write_outputs(out_dir, res) ? 0 : 1;
  }

  if (sim_type == "phich") {
    sim::PhichConfig cfg;
    cfg.ofdm.n_rb = 25;
    cfg.min_slots = 100;

    if (!config_path.empty()) {
      json::Value v;
      std::string err;
      if (!json::load_file(config_path, v, err)) { std::cerr << err << "\n"; return 1; }
      try {
        apply_ofdm_json(cfg, v);
        const json::Value& ch = v["channel"];
        if (ch.has("type")) cfg.channel = ch["type"].as_string(cfg.channel);
        if (ch.has("doppler_hz")) cfg.doppler_hz = ch["doppler_hz"].as_double(cfg.doppler_hz);
        if (ch.has("delay_spread_ns")) cfg.delay_spread_ns = ch["delay_spread_ns"].as_double(cfg.delay_spread_ns);
        if (v.has("n_cell_id")) cfg.n_cell_id = v["n_cell_id"].as_int(cfg.n_cell_id);
        if (v.has("extended_cp")) cfg.extended_cp = v["extended_cp"].as_bool(cfg.extended_cp);
        if (v.has("phich_duration")) cfg.phich_duration = v["phich_duration"].as_string(cfg.phich_duration);
        if (v.has("phich_ng")) cfg.phich_ng = v["phich_ng"].as_string(cfg.phich_ng);

        if (v.has("channels") && v["channels"].is_array()) {
          const json::Value& arr = v["channels"];
          cfg.channels.clear();
          for (std::size_t i = 0; i < arr.size(); ++i) {
            const json::Value& e = arr.at(i);
            sim::PhichChannel pc;
            pc.group_index = e["group_index"].as_int(0);
            pc.seq_index = e["seq_index"].as_int(0);
            pc.hi = e["hi"].as_int(1);
            cfg.channels.push_back(pc);
          }
        }
      } catch (const std::exception& e) { std::cerr << "config error: " << e.what() << "\n"; return 1; }
    }
    std::string err;
    if (!apply_cli(cfg, kv, out_dir, err)) { std::cerr << err << "\n"; return 2; }
    if (const auto it = kv.find("channel"); it != kv.end()) cfg.channel = it->second;
    if (const auto it = kv.find("doppler"); it != kv.end()) cfg.doppler_hz = std::stod(it->second);
    if (const auto it = kv.find("ds"); it != kv.end()) cfg.delay_spread_ns = std::stod(it->second);
    if (const auto it = kv.find("ncellid"); it != kv.end()) cfg.n_cell_id = std::stoi(it->second);
    if (const auto it = kv.find("phich-ng"); it != kv.end()) cfg.phich_ng = it->second;
    finalize_common(cfg);

    std::printf("PHYSim %s\n", kVersion);
    std::printf("link  : %s\nwave  : LTE CP-OFDM, 15 kHz, n_fft=%d, n_rb=%d, n_sym=%d, cp=%s\n", cfg.name.c_str(),
                cfg.ofdm.n_fft, cfg.ofdm.n_rb, cfg.ofdm.n_sym, cfg.extended_cp ? "extended" : "normal");
    std::printf("phich : n_cell_id=%d, duration=%s, Ng=%s, channels=%zu, channel=%s\n", cfg.n_cell_id,
                cfg.phich_duration.c_str(), cfg.phich_ng.c_str(), cfg.channels.size(), cfg.channel.c_str());
    for (const auto& c : cfg.channels)
      std::printf("        group=%d seq=%d hi=%d\n", c.group_index, c.seq_index, c.hi);
    std::printf("sweep : SNR %.1f..%.1f dB step %.1f, trials/pt=%d\n\n", cfg.snr_start_db, cfg.snr_stop_db,
                cfg.snr_step_db, cfg.min_slots);

    sim::SweepResult res;
    try { res = sim::run_phich_sweep(cfg, true); }
    catch (const std::exception& e) { std::cerr << "simulation failed: " << e.what() << "\n"; return 1; }
    std::printf("\n%s", sim::console_table(res).c_str());
    std::printf("\nelapsed %.2f s\n", res.elapsed_s);
    return write_outputs(out_dir, res) ? 0 : 1;
  }

  if (sim_type == "lte_pdcch") {
    sim::LtePdcchConfig cfg;
    cfg.ofdm.n_rb = 25;
    cfg.min_slots = 100;
    cfg.dci_len = 27;
    cfg.true_al = 4;

    if (!config_path.empty()) {
      json::Value v;
      std::string err;
      if (!json::load_file(config_path, v, err)) { std::cerr << err << "\n"; return 1; }
      try {
        apply_ofdm_json(cfg, v);
        const json::Value& ch = v["channel"];
        if (ch.has("type")) cfg.channel = ch["type"].as_string(cfg.channel);
        if (ch.has("doppler_hz")) cfg.doppler_hz = ch["doppler_hz"].as_double(cfg.doppler_hz);
        if (ch.has("delay_spread_ns")) cfg.delay_spread_ns = ch["delay_spread_ns"].as_double(cfg.delay_spread_ns);
        if (v.has("n_cell_id")) cfg.n_cell_id = v["n_cell_id"].as_int(cfg.n_cell_id);
        if (v.has("n_pdcch_sym")) cfg.n_pdcch_sym = v["n_pdcch_sym"].as_int(cfg.n_pdcch_sym);
        if (v.has("dci_len")) cfg.dci_len = v["dci_len"].as_int(cfg.dci_len);
        if (v.has("true_al")) cfg.true_al = v["true_al"].as_int(cfg.true_al);
      } catch (const std::exception& e) { std::cerr << "config error: " << e.what() << "\n"; return 1; }
    }
    std::string err;
    if (!apply_cli(cfg, kv, out_dir, err)) { std::cerr << err << "\n"; return 2; }
    if (const auto it = kv.find("channel"); it != kv.end()) cfg.channel = it->second;
    if (const auto it = kv.find("doppler"); it != kv.end()) cfg.doppler_hz = std::stod(it->second);
    if (const auto it = kv.find("ds"); it != kv.end()) cfg.delay_spread_ns = std::stod(it->second);
    if (const auto it = kv.find("ncellid"); it != kv.end()) cfg.n_cell_id = std::stoi(it->second);
    if (const auto it = kv.find("pdcch-sym"); it != kv.end()) cfg.n_pdcch_sym = std::stoi(it->second);
    if (const auto it = kv.find("dci-len"); it != kv.end()) cfg.dci_len = std::stoi(it->second);
    if (const auto it = kv.find("al"); it != kv.end()) cfg.true_al = std::stoi(it->second);
    finalize_common(cfg);

    std::printf("PHYSim %s\n", kVersion);
    std::printf("link  : %s\nwave  : LTE CP-OFDM, 15 kHz, n_fft=%d, n_rb=%d, n_sym=%d\n", cfg.name.c_str(),
                cfg.ofdm.n_rb, cfg.ofdm.n_rb, cfg.ofdm.n_sym);
    std::printf("pdcch : n_cell_id=%d, rnti=%u, DCI=%d bits, CFI=%d, true_AL=%d, channel=%s\n", cfg.n_cell_id,
                cfg.rnti, cfg.dci_len, cfg.n_pdcch_sym, cfg.true_al, cfg.channel.c_str());
    std::printf("sweep : SNR %.1f..%.1f dB step %.1f, trials/pt=%d\n\n", cfg.snr_start_db, cfg.snr_stop_db,
                cfg.snr_step_db, cfg.min_slots);

    sim::SweepResult res;
    try { res = sim::run_lte_pdcch_sweep(cfg, true); }
    catch (const std::exception& e) { std::cerr << "simulation failed: " << e.what() << "\n"; return 1; }
    std::printf("\n%s", sim::console_table(res).c_str());
    std::printf("\nelapsed %.2f s\n", res.elapsed_s);
    return write_outputs(out_dir, res) ? 0 : 1;
  }

  if (sim_type == "pbch") {
    sim::PbchConfig cfg;
    cfg.n_rb = 50;
    cfg.n_cell_id = 0;
    cfg.n_ports = 1;
    cfg.min_frames = 100;

    if (!config_path.empty()) {
      json::Value v;
      std::string err;
      if (!json::load_file(config_path, v, err)) { std::cerr << err << "\n"; return 1; }
      try {
        if (v.has("name")) cfg.name = v["name"].as_string(cfg.name);
        const json::Value& ofdm = v["ofdm"];
        if (ofdm.has("n_rb")) cfg.n_rb = ofdm["n_rb"].as_int(cfg.n_rb);
        if (ofdm.has("extended_cp")) cfg.extended_cp = ofdm["extended_cp"].as_bool(cfg.extended_cp);
        const json::Value& ch = v["channel"];
        if (ch.has("type")) cfg.channel = ch["type"].as_string(cfg.channel);
        if (ch.has("doppler_hz")) cfg.doppler_hz = ch["doppler_hz"].as_double(cfg.doppler_hz);
        if (ch.has("delay_spread_ns")) cfg.delay_spread_ns = ch["delay_spread_ns"].as_double(cfg.delay_spread_ns);
        if (ch.has("fade_mode")) cfg.fade_mode = ch["fade_mode"].as_string(cfg.fade_mode);
        if (v.has("n_cell_id")) cfg.n_cell_id = v["n_cell_id"].as_int(cfg.n_cell_id);
        if (v.has("n_ports")) cfg.n_ports = v["n_ports"].as_int(cfg.n_ports);
        const json::Value& sw = v["sweep"];
        if (sw.has("snr_start_db")) cfg.snr_start_db = static_cast<float>(sw["snr_start_db"].as_double(cfg.snr_start_db));
        if (sw.has("snr_stop_db")) cfg.snr_stop_db = static_cast<float>(sw["snr_stop_db"].as_double(cfg.snr_stop_db));
        if (sw.has("snr_step_db")) cfg.snr_step_db = static_cast<float>(sw["snr_step_db"].as_double(cfg.snr_step_db));
        const json::Value& stop = v["stop"];
        if (stop.has("target_errors")) cfg.target_errors = stop["target_errors"].as_double(cfg.target_errors);
        if (stop.has("max_frames")) cfg.max_frames = static_cast<std::uint64_t>(stop["max_frames"].as_double(double(cfg.max_frames)));
        if (stop.has("min_frames")) cfg.min_frames = stop["min_frames"].as_int(cfg.min_frames);
        if (v.has("seed")) cfg.seed = static_cast<std::uint64_t>(v["seed"].as_double(double(cfg.seed)));
        if (v.has("threads")) cfg.n_threads = v["threads"].as_int(cfg.n_threads);
      } catch (const std::exception& e) { std::cerr << "config error: " << e.what() << "\n"; return 1; }
    }
    // CLI overrides (a small subset, mirroring other link sims).
    for (const auto& [k, val] : kv) {
      if (k == "rb") cfg.n_rb = std::stoi(val);
      else if (k == "ncellid") cfg.n_cell_id = std::stoi(val);
      else if (k == "channel") cfg.channel = val;
      else if (k == "doppler") cfg.doppler_hz = std::stod(val);
      else if (k == "ds") cfg.delay_spread_ns = std::stod(val);
      else if (k == "seed") cfg.seed = std::stoull(val);
      else if (k == "threads") cfg.n_threads = std::stoi(val);
      else if (k == "snr") {
        float a = 0, b = 0, c = 0;
        if (std::sscanf(val.c_str(), "%f:%f:%f", &a, &b, &c) != 3) { std::cerr << "bad --snr format\n"; return 2; }
        cfg.snr_start_db = a; cfg.snr_stop_db = b; cfg.snr_step_db = c;
      }
    }

    std::printf("PHYSim %s\n", kVersion);
    std::printf("link  : %s\nwave  : LTE PBCH, 15 kHz, n_rb=%d, cp=%s\n", cfg.name.c_str(), cfg.n_rb,
                cfg.extended_cp ? "extended" : "normal");
    std::printf("pbch  : n_cell_id=%d, n_ports=%d, channel=%s\n", cfg.n_cell_id, cfg.n_ports, cfg.channel.c_str());
    std::printf("sweep : SNR %.1f..%.1f dB step %.1f, frames/pt=%d\n\n", cfg.snr_start_db, cfg.snr_stop_db,
                cfg.snr_step_db, cfg.min_frames);

    sim::SweepResult res;
    try { res = sim::run_pbch_sweep(cfg, true); }
    catch (const std::exception& e) { std::cerr << "simulation failed: " << e.what() << "\n"; return 1; }
    std::printf("\n%s", sim::console_table(res).c_str());
    std::printf("\nelapsed %.2f s\n", res.elapsed_s);
    return write_outputs(out_dir, res) ? 0 : 1;
  }

  std::cerr << "unknown sim type: " << sim_type
            << " (use ofdm_awgn, pdsch_tdl, pdsch_coded, ssb_search, ssb_full, pdcch, lte_pdsch, lte_pusch, lte_pdcch, phich or pbch)\n";
  return 2;
}
