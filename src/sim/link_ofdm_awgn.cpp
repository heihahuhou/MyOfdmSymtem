// phy/sim/link_ofdm_awgn.cpp
#include "phy/sim/link_ofdm_awgn.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <stdexcept>

#include "phy/channel/awgn.h"
#include "phy/common/mathx.h"
#include "phy/common/random.h"
#include "phy/nr/sequence.h"
#include "phy/sim/parallel.h"

namespace phy::sim {

std::uint64_t slot_bits(const OfdmAwgnConfig& c) {
  return static_cast<std::uint64_t>(c.ofdm.n_sym) * static_cast<std::uint64_t>(c.ofdm.n_rb * 12) *
         static_cast<std::uint64_t>(nr::qam_bits(c.qam));
}

SweepResult run_ofdm_awgn_sweep(const OfdmAwgnConfig& cfg, bool verbose) {
  const int n_sc = cfg.ofdm.n_rb * 12;
  const int n_sym = cfg.ofdm.n_sym;
  const int bps = nr::qam_bits(cfg.qam);
  const int n_symb_per_slot = n_sc * n_sym;
  const std::uint64_t bits_per_slot = static_cast<std::uint64_t>(n_symb_per_slot) * static_cast<std::uint64_t>(bps);

  if (cfg.ofdm.occupied_sc() > cfg.ofdm.n_fft)
    throw std::runtime_error("occupied subcarriers exceed FFT size (increase n_fft)");

  SweepResult res;
  res.sim_type = "ofdm_awgn_uncoded";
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
    std::uint64_t errors = 0, bits = 0;
    std::uint64_t slot_idx = 0;

    while ((slot_idx < static_cast<std::uint64_t>(cfg.min_slots) || static_cast<double>(errors) < cfg.target_errors) &&
           bits < cfg.max_bits) {
      // Fixed-size chunk (thread-count independent) so parallel and sequential runs draw
      // the same samples; each slot seeds its own RNG -> no shared state.
      std::vector<std::uint64_t> errs(static_cast<std::size_t>(kSlotChunk), 0);
      parallel_for(n_threads, kSlotChunk, [&](std::uint64_t i) {
        const std::uint64_t slot = slot_idx + i;
        rnd::Rng rng(slot_seed(cfg.seed, static_cast<std::uint64_t>(ip), slot));
        nr::OfdmGrid tx_grid, rx_grid;
        cvec time_sig;
        bvec tx_bits, rx_bits;
        fvec llr;
        std::vector<cf> symb_tx(static_cast<std::size_t>(n_symb_per_slot));
        std::vector<cf> symb_rx(static_cast<std::size_t>(n_symb_per_slot));

        rng.random_bits(tx_bits, static_cast<std::size_t>(bits_per_slot));

        // scramble: a different c_init per slot (mirrors the 38.211 5.3.1 n_RNTI/q/n_ID semantics)
        bvec scr = tx_bits;
        nr::nr_scramble(scr, nr::c_init_rnti(cfg.rnti, 0, static_cast<std::uint32_t>(slot & 0x3FFFu)));

        // modulate and fill the grid
        nr::qam_modulate(scr, static_cast<std::size_t>(n_symb_per_slot), cfg.qam, symb_tx.data(), cfg.bit_order);
        tx_grid.resize(n_sym, n_sc);
        for (int s = 0; s < n_symb_per_slot; ++s)
          tx_grid.at(s / n_sc, s % n_sc) = symb_tx[static_cast<std::size_t>(s)];

        // waveform + channel: target RE noise variance -> time-domain noise (divide by n_fft, see awgn.h)
        nr::ofdm_modulate(cfg.ofdm, tx_grid, time_sig);
        ch::add_awgn(time_sig, ch::time_noise_from_re_noise(noise_var, cfg.ofdm.n_fft), rng);
        nr::ofdm_demodulate(cfg.ofdm, time_sig, rx_grid);

        for (int s = 0; s < n_symb_per_slot; ++s) symb_rx[static_cast<std::size_t>(s)] = rx_grid.at(s / n_sc, s % n_sc);

        // demodulate + hard decision + descramble
        llr.resize(static_cast<std::size_t>(bits_per_slot));
        nr::qam_llr(symb_rx.data(), static_cast<std::size_t>(n_symb_per_slot), cfg.qam, noise_var, llr.data(),
                    cfg.bit_order);
        rx_bits.resize(static_cast<std::size_t>(bits_per_slot));
        for (std::size_t j = 0; j < rx_bits.size(); ++j) rx_bits[j] = nr::llr_hard(llr[j]);
        nr::nr_scramble(rx_bits, nr::c_init_rnti(cfg.rnti, 0, static_cast<std::uint32_t>(slot & 0x3FFFu)));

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
    p.ber_theory = math::qam_ber_awgn_theory(bps, static_cast<double>(snr_db));
    res.points.push_back(p);
    total_bits_all += bits;

    if (verbose) {
      std::printf("  SNR %6.2f dB : BER(sim)=%.4e  BER(theory)=%.4e  err=%llu slots=%llu\n", snr_db, p.ber_sim,
                  p.ber_theory, static_cast<unsigned long long>(errors), static_cast<unsigned long long>(slot_idx));
      std::fflush(stdout);
    }
  }

  const auto t1 = std::chrono::steady_clock::now();
  res.elapsed_s = std::chrono::duration<double>(t1 - t0).count();
  res.throughput_mbps = res.elapsed_s > 0.0 ? static_cast<double>(total_bits_all) / res.elapsed_s / 1e6 : 0.0;
  return res;
}

}  // namespace phy::sim
