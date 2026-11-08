// phy/sim/link_ssb.cpp
#include "phy/sim/link_ssb.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <optional>
#include <stdexcept>

#include "phy/channel/awgn.h"
#include "phy/channel/delay_line.h"
#include "phy/common/mathx.h"
#include "phy/nr/ofdm.h"
#include "phy/nr/ssb.h"

namespace phy::sim {

namespace {
constexpr int kSsbLen = 127;
constexpr int kSsbScOffset = 56;  // PSS/SSS start subcarrier within the 240-subcarrier SSB
}  // namespace

SweepResult run_ssb_search_sweep(const SsbSearchConfig& cfg, bool verbose) {
  const int n_sc = cfg.ofdm.occupied_sc();
  if (n_sc < 240) throw std::runtime_error("ssb_search: need at least 240 subcarriers (n_rb >= 20)");
  if (cfg.ofdm.n_sym < 4) throw std::runtime_error("ssb_search: need at least 4 OFDM symbols");

  SweepResult res;
  res.sim_type = "ssb_cell_search";
  res.name = cfg.name;
  res.qam = "BPSK";
  res.mu = cfg.ofdm.mu;
  res.n_fft = cfg.ofdm.n_fft;
  res.n_rb = cfg.ofdm.n_rb;
  res.n_sym = cfg.ofdm.n_sym;

  rnd::Rng rng(cfg.seed);
  nr::OfdmGrid tx_grid, rx_grid;
  cvec time_sig;

  const auto t0 = std::chrono::steady_clock::now();
  const int n_points = static_cast<int>(std::round((cfg.snr_stop_db - cfg.snr_start_db) / cfg.snr_step_db)) + 1;

  std::vector<std::int8_t> pss, sss;
  nr::pss_sequence(cfg.true_ncellid, pss);
  nr::sss_sequence(cfg.true_ncellid, sss);

  for (int ip = 0; ip < n_points; ++ip) {
    const float snr_db = cfg.snr_start_db + cfg.snr_step_db * static_cast<float>(ip);
    const float noise_var = ch::noise_var_from_snr_db(snr_db);
    const float time_noise = ch::time_noise_from_re_noise(noise_var, cfg.ofdm.n_fft);

    rng.seed(cfg.seed + static_cast<std::uint64_t>(ip) * 7919u);
    const bool fading = (cfg.channel != "awgn");
    std::optional<ch::DelayLineChannel> chan;
    if (fading)
      chan.emplace(ch::profile_from_name(cfg.channel, cfg.doppler_hz, cfg.delay_spread_ns), cfg.ofdm.sample_rate_hz(), rng);

    std::uint64_t trials = 0, fails = 0;
    while (trials < static_cast<std::uint64_t>(cfg.min_slots)) {
      // ---- TX: SSB grid (PSS at sym 0, SSS at sym 2; PBCH left empty) ----
      tx_grid.resize(cfg.ofdm.n_sym, n_sc);
      for (auto& v : tx_grid.data) v = cf(0.f, 0.f);
      nr::ssb_place_pss_sss(cfg.true_ncellid, tx_grid, 0, kSsbScOffset);

      nr::ofdm_modulate(cfg.ofdm, tx_grid, time_sig);
      if (fading) chan->process(time_sig);
      ch::add_awgn(time_sig, time_noise, rng);
      nr::ofdm_demodulate(cfg.ofdm, time_sig, rx_grid);

      // ---- RX: extract the 127-RE windows and search the cell ID ----
      cvec pss_rx(static_cast<std::size_t>(kSsbLen)), sss_rx(static_cast<std::size_t>(kSsbLen));
      for (int n = 0; n < kSsbLen; ++n) {
        pss_rx[static_cast<std::size_t>(n)] = rx_grid.at(0, kSsbScOffset + n);
        sss_rx[static_cast<std::size_t>(n)] = rx_grid.at(2, kSsbScOffset + n);
      }
      const nr::CellIdResult r = nr::ssb_detect_cell_id(pss_rx, sss_rx);
      if (r.ncellid != cfg.true_ncellid) ++fails;
      ++trials;
    }

    SweepPoint p;
    p.snr_db = snr_db;
    p.errors = fails;
    p.bits = trials;
    p.ber_sim = trials ? static_cast<double>(fails) / static_cast<double>(trials) : 0.0;  // detection failure rate
    p.ber_theory = 0.0;
    res.points.push_back(p);
    if (verbose) {
      std::printf("  SNR %6.2f dB : detection-fail=%.4e  fails=%llu/%llu\n", snr_db, p.ber_sim,
                  static_cast<unsigned long long>(fails), static_cast<unsigned long long>(trials));
      std::fflush(stdout);
    }
  }

  const auto t1 = std::chrono::steady_clock::now();
  res.elapsed_s = std::chrono::duration<double>(t1 - t0).count();
  res.throughput_mbps = 0.0;
  return res;
}

}  // namespace phy::sim
