// phy/sim/link_pdcch.cpp
#include "phy/sim/link_pdcch.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <optional>
#include <stdexcept>

#include "phy/channel/awgn.h"
#include "phy/channel/delay_line.h"
#include "phy/common/mathx.h"
#include "phy/common/random.h"
#include "phy/est/channel_estimation.h"
#include "phy/nr/modulation.h"
#include "phy/nr/ofdm.h"
#include "phy/nr/pdcch.h"
#include "phy/sim/parallel.h"

namespace phy::sim {

namespace {

// Aggregation levels searched by the blind decoder (only those that fit the CORESET).
constexpr int kAls[] = {1, 2, 4, 8};

}  // namespace

SweepResult run_pdcch_sweep(const PdcchConfig& cfg, bool verbose) {
  const int n_rb = cfg.ofdm.n_rb;
  const int duration = cfg.ofdm.n_sym;
  const int n_sc = 12 * n_rb;
  if (cfg.dci_len < 12 || cfg.dci_len > 140) throw std::runtime_error("pdcch: DCI length must be 12..140");

  // how many CCEs fit: n_rb*duration REGs / 6
  const int total_regs = n_rb * duration;
  const int total_cces = total_regs / 6;

  SweepResult res;
  res.sim_type = "pdcch";
  res.name = cfg.name;
  res.qam = "QPSK";
  res.mu = cfg.ofdm.mu;
  res.n_fft = cfg.ofdm.n_fft;
  res.n_rb = n_rb;
  res.n_sym = duration;

  const int n_threads = resolve_threads(cfg.n_threads);

  // true PDCCH resource sets
  std::vector<int> tx_data_idx, tx_dmrs_idx;
  nr::pdcch_re_indices(n_rb, duration, cfg.true_al, cfg.cce_start, tx_data_idx, tx_dmrs_idx);
  const int E_true = static_cast<int>(tx_data_idx.size()) * 2;  // QPSK

  const auto t0 = std::chrono::steady_clock::now();
  const int n_points = static_cast<int>(std::round((cfg.snr_stop_db - cfg.snr_start_db) / cfg.snr_step_db)) + 1;

  for (int ip = 0; ip < n_points; ++ip) {
    const float snr_db = cfg.snr_start_db + cfg.snr_step_db * static_cast<float>(ip);
    const float noise_var = ch::noise_var_from_snr_db(snr_db);
    const float time_noise = ch::time_noise_from_re_noise(noise_var, cfg.ofdm.n_fft);

    const bool fading = (cfg.channel != "awgn");

    std::uint64_t trials = 0, det_fails = 0, false_alarms = 0;

    while (trials < static_cast<std::uint64_t>(cfg.min_slots)) {
      std::vector<std::uint64_t> slot_miss(static_cast<std::size_t>(kSlotChunk), 0);
      std::vector<std::uint64_t> slot_fa(static_cast<std::size_t>(kSlotChunk), 0);
      parallel_for(n_threads, kSlotChunk, [&](std::uint64_t ci) {
        const std::uint64_t slot = trials + ci;
        rnd::Rng rng(slot_seed(cfg.seed, static_cast<std::uint64_t>(ip), slot));
        nr::OfdmGrid tx_grid, rx_grid;
        cvec time_sig, dmrs_sym;
        std::optional<ch::DelayLineChannel> chan;
        if (fading)
          chan.emplace(ch::profile_from_name(cfg.channel, cfg.doppler_hz, cfg.delay_spread_ns),
                       cfg.ofdm.sample_rate_hz(), rng);

        // ---- TX ----
        bvec dci;
        rng.random_bits(dci, static_cast<std::size_t>(cfg.dci_len));
      bvec cw;
      nr::dci_encode(dci.data(), cfg.dci_len, cfg.rnti, E_true, cw);
      nr::pdcch_scramble(cw, cfg.ncellid, cfg.rnti);

      cvec data_sym(static_cast<std::size_t>(tx_data_idx.size()));
      nr::qam_modulate(cw, data_sym.size(), nr::Qam::kQPSK, data_sym.data());
      nr::pdcch_dmrs(cfg.ncellid, cfg.true_al, dmrs_sym, n_rb);

      tx_grid.resize(duration, n_sc);
      for (auto& v : tx_grid.data) v = cf(0.f, 0.f);
      for (std::size_t i = 0; i < tx_data_idx.size(); ++i)
        tx_grid.at(tx_data_idx[i] / n_sc, tx_data_idx[i] % n_sc) = data_sym[i];
      for (std::size_t i = 0; i < tx_dmrs_idx.size(); ++i)
        tx_grid.at(tx_dmrs_idx[i] / n_sc, tx_dmrs_idx[i] % n_sc) = dmrs_sym[i];

      nr::ofdm_modulate(cfg.ofdm, tx_grid, time_sig);
      if (fading) chan->process(time_sig);
      ch::add_awgn(time_sig, time_noise, rng);
      nr::ofdm_demodulate(cfg.ofdm, time_sig, rx_grid);

      // ---- RX: PDCCH DM-RS channel estimation (per symbol, interpolate over subcarriers) ----
      // gather (subcarrier, LS estimate) pairs per symbol from the TRUE DM-RS positions
      std::vector<std::vector<int>> xs(static_cast<std::size_t>(duration));
      std::vector<cvec> hs(static_cast<std::size_t>(duration));
      for (std::size_t i = 0; i < tx_dmrs_idx.size(); ++i) {
        const int sym = tx_dmrs_idx[i] / n_sc, k = tx_dmrs_idx[i] % n_sc;
        xs[static_cast<std::size_t>(sym)].push_back(k);
        hs[static_cast<std::size_t>(sym)].push_back(rx_grid.at(sym, k) / dmrs_sym[i]);
      }
      std::vector<cvec> h_sym(static_cast<std::size_t>(duration));
      for (int sym = 0; sym < duration; ++sym) {
        if (xs[static_cast<std::size_t>(sym)].empty()) continue;
        cvec hs_s;
        est::moving_average_frequency(hs[static_cast<std::size_t>(sym)], 3, hs_s);
        // linear interpolation onto all subcarriers
        cvec& out = h_sym[static_cast<std::size_t>(sym)];
        const std::vector<int>& xx = xs[static_cast<std::size_t>(sym)];
        out.assign(static_cast<std::size_t>(n_sc), cf(1.f, 0.f));
        for (int k = 0; k < n_sc; ++k) {
          if (k <= xx.front()) { out[static_cast<std::size_t>(k)] = hs_s.front(); continue; }
          if (k >= xx.back()) { out[static_cast<std::size_t>(k)] = hs_s.back(); continue; }
          std::size_t j = 1;
          while (j < xx.size() && xx[j] < k) ++j;
          const float t = static_cast<float>(k - xx[j - 1]) / static_cast<float>(std::max(xx[j] - xx[j - 1], 1));
          out[static_cast<std::size_t>(k)] = hs_s[j - 1] * (1.f - t) + hs_s[j] * t;
        }
      }

      // ---- RX: blind search over aggregation levels ----
      bool found = false;
      for (int al : kAls) {
        if (al > total_cces) continue;
        std::vector<int> d_idx, m_idx;
        try {
          nr::pdcch_re_indices(n_rb, duration, al, cfg.cce_start, d_idx, m_idx);
        } catch (...) {
          continue;
        }
        const int E = static_cast<int>(d_idx.size()) * 2;
        std::vector<float> llr(static_cast<std::size_t>(E));
        std::size_t bitpos = 0;
        for (std::size_t i = 0; i < d_idx.size(); ++i) {
          const int sym = d_idx[i] / n_sc, k = d_idx[i] % n_sc;
          const cf h = h_sym[static_cast<std::size_t>(sym)].empty() ? cf(1.f, 0.f)
                                                                   : h_sym[static_cast<std::size_t>(sym)][static_cast<std::size_t>(k)];
          const float h2 = std::max(std::norm(h), 1e-6f);
          const cf eq = std::conj(h) * rx_grid.at(sym, k) / h2;
          nr::qam_llr(&eq, 1, nr::Qam::kQPSK, noise_var / h2, &llr[bitpos], nr::BitOrder::kBlockI);
          bitpos += 2;
        }
        nr::pdcch_descramble_llr(llr, cfg.ncellid, cfg.rnti);

        bvec out;
        if (nr::dci_decode(llr.data(), E, cfg.rnti, cfg.dci_len, out)) {
          found = true;
          if (al != cfg.true_al || out != dci) slot_fa[static_cast<std::size_t>(ci)] = 1;
          break;
        }
      }

      if (!found) slot_miss[static_cast<std::size_t>(ci)] = 1;
      });
      for (std::uint64_t ci = 0; ci < kSlotChunk; ++ci) {
        det_fails += slot_miss[static_cast<std::size_t>(ci)];
        false_alarms += slot_fa[static_cast<std::size_t>(ci)];
      }
      trials += kSlotChunk;
    }

    SweepPoint p;
    p.snr_db = snr_db;
    p.errors = det_fails;
    p.bits = trials;
    p.ber_sim = trials ? static_cast<double>(det_fails) / static_cast<double>(trials) : 0.0;   // miss rate
    p.ber_theory = trials ? static_cast<double>(false_alarms) / static_cast<double>(trials) : 0.0;  // false alarm
    res.points.push_back(p);
    if (verbose) {
      std::printf("  SNR %6.2f dB : miss=%.4e  false-alarm=%.4e  (AL=%d, %d CCEs, DCI=%d bits)\n", snr_db, p.ber_sim,
                  p.ber_theory, cfg.true_al, total_cces, cfg.dci_len);
      std::fflush(stdout);
    }
  }

  const auto t1 = std::chrono::steady_clock::now();
  res.elapsed_s = std::chrono::duration<double>(t1 - t0).count();
  res.throughput_mbps = 0.0;
  return res;
}

}  // namespace phy::sim
