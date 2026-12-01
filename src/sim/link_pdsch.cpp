// phy/sim/link_pdsch.cpp
#include "phy/sim/link_pdsch.h"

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
#include "phy/nr/dmrs.h"
#include "phy/nr/sequence.h"
#include "phy/sim/parallel.h"

namespace phy::sim {

std::uint64_t pdsch_slot_bits(const PdschTdlConfig& c) {
  return static_cast<std::uint64_t>(c.ofdm.n_sym - 1) * static_cast<std::uint64_t>(c.ofdm.n_rb * 12) *
         static_cast<std::uint64_t>(nr::qam_bits(c.qam));
}

SweepResult run_pdsch_tdl_sweep(const PdschTdlConfig& cfg, bool verbose) {
  const int n_sc = cfg.ofdm.n_rb * 12;
  const int n_sym = cfg.ofdm.n_sym;
  const int l0 = cfg.dmrs_l0;
  const int bps = nr::qam_bits(cfg.qam);
  if (l0 < 0 || l0 >= n_sym) throw std::runtime_error("dmrs_l0 out of range");
  if (cfg.ofdm.occupied_sc() > cfg.ofdm.n_fft) throw std::runtime_error("occupied subcarriers exceed FFT size");

  const std::uint64_t bits_per_slot = pdsch_slot_bits(cfg);
  const std::size_t half = static_cast<std::size_t>(n_sc) / 2;

  SweepResult res;
  res.sim_type = "pdsch_dmrs_tdl";
  res.name = cfg.name;
  res.qam = nr::qam_to_string(cfg.qam);
  res.mu = cfg.ofdm.mu;
  res.n_fft = cfg.ofdm.n_fft;
  res.n_rb = cfg.ofdm.n_rb;
  res.n_sym = n_sym;

  const int n_threads = resolve_threads(cfg.n_threads);

  const auto t0 = std::chrono::steady_clock::now();
  std::uint64_t total_bits_all = 0;

  const int n_points = static_cast<int>(std::round((cfg.snr_stop_db - cfg.snr_start_db) / cfg.snr_step_db)) + 1;
  for (int ip = 0; ip < n_points; ++ip) {
    const float snr_db = cfg.snr_start_db + cfg.snr_step_db * static_cast<float>(ip);
    const float noise_var = ch::noise_var_from_snr_db(snr_db);
    const float time_noise = ch::time_noise_from_re_noise(noise_var, cfg.ofdm.n_fft);

    const bool fading = (cfg.channel != "awgn");
    const ch::DelayLineProfile prof =
        fading ? ch::profile_from_name(cfg.channel, cfg.doppler_hz, cfg.delay_spread_ns) : ch::DelayLineProfile{};

    std::uint64_t errors = 0, bits = 0;
    std::uint64_t slot_idx = 0;

    // NOTE: with per-slot RNG seeding every slot draws an independent channel realization
    // (block fading); the "continuous" fade_mode's slot-to-slot channel memory only exists
    // in the legacy single-stream model and is not reproduced here.
    while ((slot_idx < static_cast<std::uint64_t>(cfg.min_slots) || static_cast<double>(errors) < cfg.target_errors) &&
           bits < cfg.max_bits) {
      std::vector<std::uint64_t> errs(static_cast<std::size_t>(kSlotChunk), 0);
      parallel_for(n_threads, kSlotChunk, [&](std::uint64_t i) {
        const std::uint64_t slot = slot_idx + i;
        rnd::Rng rng(slot_seed(cfg.seed, static_cast<std::uint64_t>(ip), slot));
        nr::OfdmGrid tx_grid, rx_grid;
        cvec time_sig, tx_pilots, rx_pilots, h_pilots, h_all;

        // Independent channel realization for this slot (block fading).
        std::optional<ch::DelayLineChannel> chan;
        if (fading) chan.emplace(prof, cfg.ofdm.sample_rate_hz(), rng);

        // ---- TX ----
        bvec tx_bits;
        rng.random_bits(tx_bits, static_cast<std::size_t>(bits_per_slot));
        bvec scr = tx_bits;
        const std::uint32_t c_init = nr::c_init_rnti(cfg.rnti, 0, static_cast<std::uint32_t>(slot & 0x3FFFu));
        nr::nr_scramble(scr, c_init);

        tx_grid.resize(n_sym, n_sc);
        for (auto& v : tx_grid.data) v = cf(0.f, 0.f);

        // DM-RS pilots on even subcarriers of symbol l0
        nr::pdsch_dmrs_type1(nr::DmrsConfig{0, 0, l0}, static_cast<int>(slot), n_sc, tx_pilots);
        for (std::size_t m = 0; m < half; ++m) tx_grid.at(l0, static_cast<int>(2 * m)) = tx_pilots[m];

        // Data symbols on all other symbols
        std::size_t s = 0;
        for (int l = 0; l < n_sym; ++l) {
          if (l == l0) continue;
          for (int k = 0; k < n_sc; ++k) {
            // encode one symbol worth of bits at offset s*bps
            cf sym;
            {
              bvec chunk(static_cast<std::size_t>(bps));
              for (int b = 0; b < bps; ++b) chunk[static_cast<std::size_t>(b)] = scr[s * static_cast<std::size_t>(bps) + static_cast<std::size_t>(b)];
              nr::qam_modulate(chunk, 1, cfg.qam, &sym, cfg.bit_order);
            }
            tx_grid.at(l, k) = sym;
            ++s;
          }
        }

        // ---- Channel ----
        nr::ofdm_modulate(cfg.ofdm, tx_grid, time_sig);
        if (fading) chan->process(time_sig);
        ch::add_awgn(time_sig, time_noise, rng);
        nr::ofdm_demodulate(cfg.ofdm, time_sig, rx_grid);

        // ---- Channel estimation: LS -> frequency smoothing -> interpolation ----
        rx_pilots.resize(half);
        for (std::size_t m = 0; m < half; ++m) rx_pilots[m] = rx_grid.at(l0, static_cast<int>(2 * m));
        est::ls_estimate(rx_pilots, tx_pilots, h_pilots);
        cvec h_smooth;
        est::moving_average_frequency(h_pilots, cfg.est_smooth, h_smooth);
        est::interp_frequency_even(h_smooth, h_all);

        // ---- Equalize + soft-decode, per RE (H varies per subcarrier) ----
        std::vector<float> llr(static_cast<std::size_t>(bits_per_slot));
        std::size_t bitpos = 0;
        for (int l = 0; l < n_sym; ++l) {
          if (l == l0) continue;
          for (int k = 0; k < n_sc; ++k) {
            cf eq;
            float nv;
            {
              const float h2 = std::max(std::norm(h_all[static_cast<std::size_t>(k)]), 1e-6f);
              // UNBIASED (ZF) equalizer: eq = conj(h)*rx/h2, post-equalization noise var = sigma2/h2.
              // The biased MMSE (denom = h2 + sigma2) with the ZF variance inflates LLRs at low SNR
              // (LLR too optimistic); use the same unbiased path as the SSB/LTE links.
              eq = std::conj(h_all[static_cast<std::size_t>(k)]) * rx_grid.at(l, k) / h2;
              nv = noise_var / h2;
            }
            nr::qam_llr(&eq, 1, cfg.qam, nv, &llr[bitpos], cfg.bit_order);
            bitpos += static_cast<std::size_t>(bps);
          }
        }

        // ---- Hard decision + descramble + count ----
        bvec rx_bits(static_cast<std::size_t>(bits_per_slot));
        for (std::size_t j = 0; j < rx_bits.size(); ++j) rx_bits[j] = nr::llr_hard(llr[j]);
        nr::nr_scramble(rx_bits, c_init);
        std::uint64_t e = 0;
        for (std::size_t j = 0; j < rx_bits.size(); ++j)
          if (rx_bits[j] != tx_bits[j]) ++e;
        errs[static_cast<std::size_t>(i)] = e;
      });
      for (std::uint64_t i = 0; i < kSlotChunk; ++i) errors += errs[static_cast<std::size_t>(i)];
      bits += bits_per_slot * kSlotChunk;
      slot_idx += kSlotChunk;
    }

    SweepPoint p;
    p.snr_db = snr_db;
    p.bits = bits;
    p.errors = errors;
    p.ber_sim = bits ? static_cast<double>(errors) / static_cast<double>(bits) : 0.0;
    p.ber_theory = math::qam_ber_awgn_theory(bps, static_cast<double>(snr_db));  // AWGN reference (no fading)
    res.points.push_back(p);
    total_bits_all += bits;

    if (verbose) {
      std::printf("  SNR %6.2f dB : BER(sim)=%.4e  err=%llu slots=%llu\n", snr_db, p.ber_sim,
                  static_cast<unsigned long long>(errors), static_cast<unsigned long long>(slot_idx));
      std::fflush(stdout);
    }
  }

  const auto t1 = std::chrono::steady_clock::now();
  res.elapsed_s = std::chrono::duration<double>(t1 - t0).count();
  res.throughput_mbps = res.elapsed_s > 0.0 ? static_cast<double>(total_bits_all) / res.elapsed_s / 1e6 : 0.0;
  return res;
}

}  // namespace phy::sim
