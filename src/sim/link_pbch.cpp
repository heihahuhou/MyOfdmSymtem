// phy/sim/link_pbch.cpp
#include "phy/sim/link_pbch.h"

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
#include "phy/lte/ctrl.h"
#include "phy/lte/ofdm.h"
#include "phy/lte/pdsch.h"
#include "phy/nr/modulation.h"
#include "phy/nr/sequence.h"
#include "phy/sim/parallel.h"

namespace phy::sim {

SweepResult run_pbch_sweep(const PbchConfig& cfg, bool verbose) {
  if (cfg.n_ports != 1 && cfg.n_ports != 2 && cfg.n_ports != 4)
    throw std::runtime_error("pbch: n_ports must be 1, 2 or 4");

  const phy::lte::LteOfdmParams op = phy::lte::lte_ofdm_params(cfg.n_rb, cfg.extended_cp);
  const int n_sc = op.occupied_sc();
  const int n_sym = op.n_sym();
  const int n_fft = op.n_fft;

  // PBCH resource elements (240 for the centre 72 subcarriers over 4 symbols).
  std::vector<int> pbch_re, pbch_k, pbch_l;
  phy::lte::lte_pbch_indices(cfg.n_rb, cfg.n_cell_id, cfg.extended_cp, pbch_re, pbch_k, pbch_l);
  const int n_re = static_cast<int>(pbch_re.size());  // 240
  if (n_re != 240) throw std::runtime_error("pbch: expected 240 PBCH REs");

  // CRS reference signal (port 0) for channel estimation.
  std::vector<int> crs_idx;
  cvec crs_sym;
  phy::lte::lte_crs_port0(op, cfg.n_cell_id, crs_idx, crs_sym);

  SweepResult res;
  res.sim_type = "lte_pbch";
  res.name = cfg.name;
  res.qam = "QPSK";
  res.mu = 0;
  res.n_fft = n_fft;
  res.n_rb = cfg.n_rb;
  res.n_sym = n_sym;

  const int n_threads = resolve_threads(cfg.n_threads);

  const auto t0 = std::chrono::steady_clock::now();
  std::uint64_t total_frames_all = 0;

  const int n_points =
      static_cast<int>(std::round((cfg.snr_stop_db - cfg.snr_start_db) / cfg.snr_step_db)) + 1;

  for (int ip = 0; ip < n_points; ++ip) {
    const float snr_db = cfg.snr_start_db + cfg.snr_step_db * static_cast<float>(ip);
    const float noise_var = ch::noise_var_from_snr_db(snr_db);
    const float time_noise = ch::time_noise_from_re_noise(noise_var, n_fft);

    const bool fading = (cfg.channel != "awgn");
    const ch::DelayLineProfile prof =
        fading ? ch::profile_from_name(cfg.channel, cfg.doppler_hz, cfg.delay_spread_ns)
               : ch::DelayLineProfile{};

    std::uint64_t err_frames = 0, frames = 0;

    while ((frames < static_cast<std::uint64_t>(cfg.min_frames) ||
            static_cast<double>(err_frames) < cfg.target_errors) &&
           frames < cfg.max_frames) {
      std::vector<std::uint64_t> frame_err(static_cast<std::size_t>(kSlotChunk), 0);
      parallel_for(n_threads, kSlotChunk, [&](std::uint64_t ci) {
        const std::uint64_t frame = frames + ci;
        rnd::Rng rng(slot_seed(cfg.seed, static_cast<std::uint64_t>(ip), frame));
        phy::lte::LteGrid tx_grid, rx_grid;
        cvec time_sig;
        // Independent channel realization per radio frame (block fading).
        std::optional<ch::DelayLineChannel> chan;
        if (fading) chan.emplace(prof, op.sample_rate_hz(), rng);

        // ---- TX: MIB -> BCH codeword (1920 bits) ----
        bvec mib;
        rng.random_bits(mib, 24);
      bvec cw;
      phy::lte::lte_bch_encode(mib.data(), cfg.n_ports, cw);  // 1920 bits

      // ---- PBCH scrambling (c_init = N_ID^cell) over all 1920 bits ----
      phy::lte::lte_pbch_scramble(cw, cfg.n_cell_id);

      // ---- QPSK: 960 symbols; this frame carries block 0 (symbols 0..239, bits 0..479) ----
      const int block_bits = 2 * n_re;  // 480 bits per radio frame
      bvec block(static_cast<std::size_t>(block_bits));
      for (int i = 0; i < block_bits; ++i) block[static_cast<std::size_t>(i)] = cw[static_cast<std::size_t>(i)];
      cvec pbch_sym(static_cast<std::size_t>(n_re));
      phy::nr::qam_modulate(block, n_re, phy::nr::Qam::kQPSK, pbch_sym.data());

      // ---- Build the TX grid: PBCH data + CRS ----
      tx_grid.resize(n_sym, n_sc);
      for (auto& v : tx_grid.data) v = cf(0.f, 0.f);
      for (int i = 0; i < n_re; ++i) tx_grid.at(pbch_l[static_cast<std::size_t>(i)], pbch_k[static_cast<std::size_t>(i)]) =
          pbch_sym[static_cast<std::size_t>(i)];
      for (std::size_t i = 0; i < crs_idx.size(); ++i)
        tx_grid.at(crs_idx[i] / n_sc, crs_idx[i] % n_sc) = crs_sym[i];

      // ---- Channel ----
      phy::lte::lte_ofdm_modulate(op, tx_grid, time_sig);
      if (fading) chan->process(time_sig);
      ch::add_awgn(time_sig, time_noise, rng);
      phy::lte::lte_ofdm_demodulate(op, time_sig, rx_grid);

      // ---- Channel estimation from CRS (per CRS symbol, interpolate over subcarriers) ----
      // Gather LS estimates per OFDM symbol from the CRS positions.
      std::vector<std::vector<int>> xs(static_cast<std::size_t>(n_sym));
      std::vector<cvec> hs(static_cast<std::size_t>(n_sym));
      for (std::size_t i = 0; i < crs_idx.size(); ++i) {
        const int sym = crs_idx[i] / n_sc, k = crs_idx[i] % n_sc;
        xs[static_cast<std::size_t>(sym)].push_back(k);
        hs[static_cast<std::size_t>(sym)].push_back(rx_grid.at(sym, k) / crs_sym[i]);
      }
      std::vector<cvec> h_sym(static_cast<std::size_t>(n_sym));
      for (int sym = 0; sym < n_sym; ++sym) {
        const std::vector<int>& xx = xs[static_cast<std::size_t>(sym)];
        if (xx.empty()) continue;
        cvec hs_s;
        phy::est::moving_average_frequency(hs[static_cast<std::size_t>(sym)], 3, hs_s);
        cvec& out = h_sym[static_cast<std::size_t>(sym)];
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

      // ---- Equalize the PBCH REs and soft-decode to 1920 LLRs (other blocks erased) ----
      std::vector<float> llr1920(1920, 0.f);
      std::size_t bitpos = 0;
      for (int i = 0; i < n_re; ++i) {
        const int sym = pbch_l[static_cast<std::size_t>(i)];
        const int k = pbch_k[static_cast<std::size_t>(i)];
        const cf h = h_sym[static_cast<std::size_t>(sym)].empty() ? cf(1.f, 0.f)
                                                                  : h_sym[static_cast<std::size_t>(sym)][static_cast<std::size_t>(k)];
        const float h2 = std::max(std::norm(h), 1e-6f);
        const cf eq = std::conj(h) * rx_grid.at(sym, k) / h2;
        phy::nr::qam_llr(&eq, 1, phy::nr::Qam::kQPSK, noise_var / h2, &llr1920[bitpos], phy::nr::BitOrder::kInterleaved);
        bitpos += 2;
      }

      // ---- Descramble the 1920 LLRs ----
      fvec llr_f(llr1920.begin(), llr1920.end());
      phy::lte::lte_pbch_descramble_llr(llr_f, cfg.n_cell_id);

      // ---- BCH decode ----
      bvec mib_rx;
      const bool ok = phy::lte::lte_bch_decode(llr_f.data(), cfg.n_ports, mib_rx);

      frame_err[static_cast<std::size_t>(ci)] = (!ok || mib_rx != mib) ? 1 : 0;
      });
      for (std::uint64_t ci = 0; ci < kSlotChunk; ++ci) err_frames += frame_err[static_cast<std::size_t>(ci)];
      frames += kSlotChunk;
    }

    SweepPoint p;
    p.snr_db = snr_db;
    p.bits = frames;
    p.errors = err_frames;
    p.ber_sim = frames ? static_cast<double>(err_frames) / static_cast<double>(frames) : 0.0;  // BLER
    p.ber_theory = 0.0;
    res.points.push_back(p);
    total_frames_all += frames;

    if (verbose) {
      std::printf("  SNR %6.2f dB : BLER=%.4e  err=%llu frames=%llu\n", snr_db, p.ber_sim,
                  static_cast<unsigned long long>(err_frames), static_cast<unsigned long long>(frames));
      std::fflush(stdout);
    }
  }

  const auto t1 = std::chrono::steady_clock::now();
  res.elapsed_s = std::chrono::duration<double>(t1 - t0).count();
  res.throughput_mbps = res.elapsed_s > 0.0 ? static_cast<double>(total_frames_all) / res.elapsed_s / 1e6 : 0.0;
  return res;
}

}  // namespace phy::sim
