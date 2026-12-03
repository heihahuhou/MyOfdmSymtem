// phy/sim/link_pdsch_coded.cpp
#include "phy/sim/link_pdsch_coded.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <optional>
#include <stdexcept>

#include "phy/channel/awgn.h"
#include "phy/channel/delay_line.h"
#include "phy/coding/crc.h"
#include "phy/coding/ldpc.h"
#include "phy/coding/segment.h"
#include "phy/common/mathx.h"
#include "phy/dsp/fft.h"
#include "phy/est/channel_estimation.h"
#include "phy/nr/dmrs.h"
#include "phy/nr/modulation.h"
#include "phy/nr/sequence.h"
#include "phy/sim/parallel.h"

namespace phy::sim {

namespace {

int select_bgn(int A, double R) {
  if (A <= 292 || (A <= 3824 && R <= 0.67) || R <= 0.25) return 2;
  return 1;
}

int per_cb_E(int c, int C, int G, int Qm) {
  const int Gsym = G / Qm;
  const int base = Gsym / C;
  const int rem = Gsym % C;
  return (c < C - rem) ? Qm * base : Qm * (base + 1);
}

// PUSCH-style DM-RS covering every subcarrier (QPSK from the Gold sequence). Used for
// transform precoding, where comb-2 pilots + frequency interpolation would distort the
// DFT-precoded data.
void pusch_dmrs_full(int n_sc, cvec& out) {
  const std::uint32_t c_init = ((1u << 17) * 15u) & ((1u << 31) - 1u);
  nr::GoldSequence g(c_init);
  const float kInvSqrt2 = 1.f / std::sqrt(2.f);
  out.resize(static_cast<std::size_t>(n_sc));
  for (int m = 0; m < n_sc; ++m) {
    const float b0 = 1.f - 2.f * static_cast<float>(g.next());
    const float b1 = 1.f - 2.f * static_cast<float>(g.next());
    out[static_cast<std::size_t>(m)] = cf(kInvSqrt2 * b0, kInvSqrt2 * b1);
  }
}

}  // namespace

SweepResult run_pdsch_coded_sweep(const PdschCodedConfig& cfg, bool verbose) {
  const int n_sc = cfg.ofdm.n_rb * 12;
  const int n_sym = cfg.ofdm.n_sym;
  const int l0 = cfg.dmrs_l0;
  const int Qm = nr::qam_bits(cfg.qam);
  if (l0 < 0 || l0 >= n_sym) throw std::runtime_error("dmrs_l0 out of range");
  if (cfg.ofdm.occupied_sc() > cfg.ofdm.n_fft) throw std::runtime_error("occupied subcarriers exceed FFT size");

  const int data_re = n_sc * (n_sym - 1);
  const int G = data_re * Qm;
  const int A = std::max(1, static_cast<int>(std::floor(G * cfg.code_rate)) - 24);
  const int B = A + 24;
  const int bgn = select_bgn(A, cfg.code_rate);
  const coding::LdpcSegInfo seg = coding::ldpc_segmentation_info(B, bgn);

  SweepResult res;
  res.sim_type = cfg.transform_precoding ? "pusch_coded"
                                         : (cfg.max_retx > 0 ? "pdsch_coded_harq" : "pdsch_coded");
  res.name = cfg.name;
  res.qam = nr::qam_to_string(cfg.qam);
  res.mu = cfg.ofdm.mu;
  res.n_fft = cfg.ofdm.n_fft;
  res.n_rb = cfg.ofdm.n_rb;
  res.n_sym = n_sym;

  const std::size_t half = static_cast<std::size_t>(n_sc) / 2;

  std::vector<int> E_c(static_cast<std::size_t>(seg.C));
  for (int c = 0; c < seg.C; ++c) E_c[static_cast<std::size_t>(c)] = per_cb_E(c, seg.C, G, Qm);

  const int n_threads = resolve_threads(cfg.n_threads);

  const auto t0 = std::chrono::steady_clock::now();
  std::uint64_t total_bits_all = 0;

  const int n_points = static_cast<int>(std::round((cfg.snr_stop_db - cfg.snr_start_db) / cfg.snr_step_db)) + 1;
  for (int ip = 0; ip < n_points; ++ip) {
    const float snr_db = cfg.snr_start_db + cfg.snr_step_db * static_cast<float>(ip);
    const float noise_var = ch::noise_var_from_snr_db(snr_db);
    const float time_noise = ch::time_noise_from_re_noise(noise_var, cfg.ofdm.n_fft);

    const bool fading = (cfg.channel != "awgn");

    std::uint64_t slots = 0, block_errors = 0, total_tx = 0;
    while (slots < static_cast<std::uint64_t>(cfg.min_slots)) {
      std::vector<std::uint64_t> slot_err(static_cast<std::size_t>(kSlotChunk), 0);
      std::vector<std::uint64_t> slot_tx(static_cast<std::size_t>(kSlotChunk), 0);
      parallel_for(n_threads, kSlotChunk, [&](std::uint64_t ci) {
        const std::uint64_t slot = slots + ci;
        rnd::Rng rng(slot_seed(cfg.seed, static_cast<std::uint64_t>(ip), slot));
        nr::OfdmGrid tx_grid, rx_grid;
        cvec time_sig, tx_pilots, rx_pilots, h_pilots, h_smooth, h_all;
        bvec tb, tb_crc, scr;
        std::vector<bvec> cbs, cws, dec_cbs;
        // Every slot gets an independent channel realization (block fading), seeded by the
        // per-slot RNG; HARQ retransmissions of one TB share that realization.
        std::optional<ch::DelayLineChannel> chan;
        if (fading)
          chan.emplace(ch::profile_from_name(cfg.channel, cfg.doppler_hz, cfg.delay_spread_ns),
                       cfg.ofdm.sample_rate_hz(), rng);

        // ---- encode TB once ----
        rng.random_bits(tb, static_cast<std::size_t>(A));
        tb_crc = tb;
        coding::crc_append(tb_crc, coding::CrcType::CRC24A);
        coding::ldpc_segment(tb_crc.data(), B, bgn, cbs);
        cws.resize(static_cast<std::size_t>(seg.C));
        for (int c = 0; c < seg.C; ++c)
          coding::ldpc_encode(cbs[static_cast<std::size_t>(c)].data(), seg.K, bgn, cws[static_cast<std::size_t>(c)]);

        // LLR accumulation buffers (full codeword per CB), for HARQ soft combining
        const int Nfull = coding::ldpc_params(bgn, seg.K).N;
        std::vector<fvec> accum(static_cast<std::size_t>(seg.C), fvec(static_cast<std::size_t>(Nfull), 0.0f));

        bool success = false;
        int tx_used = 0;
        for (int t = 0; t <= cfg.max_retx && !success; ++t) {
        const int rv = t % 4;
        ++tx_used;

        // ---- TX: rate match (rv), scramble, modulate, grid ----
        bvec coded;
        coded.reserve(static_cast<std::size_t>(G));
        for (int c = 0; c < seg.C; ++c) {
          bvec rm;
          coding::ldpc_rate_match(cws[static_cast<std::size_t>(c)].data(), seg.K, seg.F, bgn,
                                  E_c[static_cast<std::size_t>(c)], rv, Qm, rm);
          coded.insert(coded.end(), rm.begin(), rm.end());
        }
        scr = coded;
        nr::nr_scramble(scr, nr::c_init_rnti(cfg.rnti, 0, static_cast<std::uint32_t>(slot & 0x3FFFu)));

        tx_grid.resize(n_sym, n_sc);
        for (auto& v : tx_grid.data) v = cf(0.f, 0.f);
        if (cfg.transform_precoding) {
          pusch_dmrs_full(n_sc, tx_pilots);
          for (int k = 0; k < n_sc; ++k) tx_grid.at(l0, k) = tx_pilots[static_cast<std::size_t>(k)];
        } else {
          nr::pdsch_dmrs_type1(nr::DmrsConfig{0, 0, l0}, static_cast<int>(slot), n_sc, tx_pilots);
          for (std::size_t m = 0; m < half; ++m) tx_grid.at(l0, static_cast<int>(2 * m)) = tx_pilots[m];
        }
        {
          std::size_t s = 0;
          for (int l = 0; l < n_sym; ++l) {
            if (l == l0) continue;
            for (int k = 0; k < n_sc; ++k) {
              bvec chunk(static_cast<std::size_t>(Qm));
              for (int b = 0; b < Qm; ++b)
                chunk[static_cast<std::size_t>(b)] = scr[s * static_cast<std::size_t>(Qm) + static_cast<std::size_t>(b)];
              cf sym;
              nr::qam_modulate(chunk, 1, cfg.qam, &sym, cfg.bit_order);
              tx_grid.at(l, k) = sym;
              ++s;
            }
          }
        }
        // transform precoding (DFT-s-OFDM): DFT each data symbol, normalized by 1/sqrt(M)
        if (cfg.transform_precoding) {
          dsp::Fft dft(static_cast<std::size_t>(n_sc));
          std::vector<cf> buf(static_cast<std::size_t>(n_sc));
          const float scale = 1.f / std::sqrt(static_cast<float>(n_sc));
          for (int l = 0; l < n_sym; ++l) {
            if (l == l0) continue;
            for (int k = 0; k < n_sc; ++k) buf[static_cast<std::size_t>(k)] = tx_grid.at(l, k);
            dft.forward(buf.data());
            for (int k = 0; k < n_sc; ++k) tx_grid.at(l, k) = buf[static_cast<std::size_t>(k)] * scale;
          }
        }

        // ---- channel ----
        nr::ofdm_modulate(cfg.ofdm, tx_grid, time_sig);
        if (fading) chan->process(time_sig);
        ch::add_awgn(time_sig, time_noise, rng);
        nr::ofdm_demodulate(cfg.ofdm, time_sig, rx_grid);

        // ---- RX: channel estimation ----
        if (cfg.transform_precoding) {
          // full-subcarrier pilots -> LS, then frequency smoothing (channel is smooth in f)
          rx_pilots.resize(static_cast<std::size_t>(n_sc));
          for (int k = 0; k < n_sc; ++k) rx_pilots[static_cast<std::size_t>(k)] = rx_grid.at(l0, k);
          est::ls_estimate(rx_pilots, tx_pilots, h_pilots);
          est::moving_average_frequency(h_pilots, cfg.est_smooth, h_smooth);
          h_all = h_smooth;
        } else {
          rx_pilots.resize(half);
          for (std::size_t m = 0; m < half; ++m) rx_pilots[m] = rx_grid.at(l0, static_cast<int>(2 * m));
          est::ls_estimate(rx_pilots, tx_pilots, h_pilots);
          est::moving_average_frequency(h_pilots, cfg.est_smooth, h_smooth);
          est::interp_frequency_even(h_smooth, h_all);
        }

        // ---- RX: soft demod ----
        std::vector<float> llr(static_cast<std::size_t>(G));
        std::size_t bitpos = 0;
        std::vector<cf> eqbuf(static_cast<std::size_t>(n_sc));
        std::vector<float> nvbuf(static_cast<std::size_t>(n_sc));
        dsp::Fft dft_rx(static_cast<std::size_t>(n_sc));
        for (int l = 0; l < n_sym; ++l) {
          if (l == l0) continue;
          for (int k = 0; k < n_sc; ++k) {
            const float h2 = std::max(std::norm(h_all[static_cast<std::size_t>(k)]), 1e-6f);
            // UNBIASED (ZF) equalizer, matching the SSB/LTE links (biased MMSE + ZF variance
            // over-optimistic LLRs at low SNR).
            eqbuf[static_cast<std::size_t>(k)] = std::conj(h_all[static_cast<std::size_t>(k)]) * rx_grid.at(l, k) / h2;
            nvbuf[static_cast<std::size_t>(k)] = noise_var / h2;
          }
          if (cfg.transform_precoding) {
            // inverse transform: (1/sqrt(M)) * IDFT of the equalized subcarriers
            dft_rx.inverse(eqbuf.data());  // (1/M) * sum
            const float sc = std::sqrt(static_cast<float>(n_sc));
            float nv_avg = 0.f;
            for (int k = 0; k < n_sc; ++k) {
              eqbuf[static_cast<std::size_t>(k)] *= sc;
              nv_avg += nvbuf[static_cast<std::size_t>(k)];
            }
            nv_avg /= static_cast<float>(n_sc);
            for (int k = 0; k < n_sc; ++k) {
              nr::qam_llr(&eqbuf[static_cast<std::size_t>(k)], 1, cfg.qam, nv_avg, &llr[bitpos], cfg.bit_order);
              bitpos += static_cast<std::size_t>(Qm);
            }
          } else {
            for (int k = 0; k < n_sc; ++k) {
              nr::qam_llr(&eqbuf[static_cast<std::size_t>(k)], 1, cfg.qam, nvbuf[static_cast<std::size_t>(k)], &llr[bitpos],
                          cfg.bit_order);
              bitpos += static_cast<std::size_t>(Qm);
            }
          }
        }
        // de-scramble
        {
          nr::GoldSequence g(nr::c_init_rnti(cfg.rnti, 0, static_cast<std::uint32_t>(slot & 0x3FFFu)));
          for (std::size_t i = 0; i < llr.size(); ++i)
            if (g.next()) llr[i] = -llr[i];
        }

        // ---- RX: rate recover (rv) + accumulate ----
        std::size_t offset = 0;
        for (int c = 0; c < seg.C; ++c) {
          const int Ec = E_c[static_cast<std::size_t>(c)];
          fvec full;
          coding::ldpc_rate_recover(&llr[offset], seg.K, seg.F, bgn, Ec, rv, Qm, full);
          offset += static_cast<std::size_t>(Ec);
          for (std::size_t i = 0; i < full.size(); ++i) accum[static_cast<std::size_t>(c)][i] += full[i];
        }

        // ---- decode + CRC ----
        dec_cbs.clear();
        for (int c = 0; c < seg.C; ++c) {
          bvec dec;
          coding::ldpc_decode_bits(accum[static_cast<std::size_t>(c)].data(), seg.K, bgn, cfg.ldpc_iter, 0.75f, dec);
          dec_cbs.push_back(std::move(dec));
        }
        bvec rec;
        coding::ldpc_desegment(dec_cbs, B, bgn, rec);
        if (coding::crc_check(rec, coding::CrcType::CRC24A)) success = true;
        }

        slot_err[static_cast<std::size_t>(ci)] = success ? 0 : 1;
        slot_tx[static_cast<std::size_t>(ci)] = static_cast<std::uint64_t>(tx_used);
      });
      for (std::uint64_t ci = 0; ci < kSlotChunk; ++ci) {
        block_errors += slot_err[static_cast<std::size_t>(ci)];
        total_tx += slot_tx[static_cast<std::size_t>(ci)];
      }
      slots += kSlotChunk;
    }

    SweepPoint p;
    p.snr_db = snr_db;
    p.errors = block_errors;
    p.bits = slots;
    p.ber_sim = slots ? static_cast<double>(block_errors) / static_cast<double>(slots) : 0.0;
    p.ber_theory = slots ? static_cast<double>(total_tx) / static_cast<double>(slots) : 0.0;  // avg #tx (throughput indicator)
    res.points.push_back(p);
    total_bits_all += slots * static_cast<std::uint64_t>(A);
    if (verbose) {
      std::printf("  SNR %6.2f dB : BLER=%.4e  err=%llu/%llu  avg_tx=%.2f  (A=%d C=%d K=%d Zc=%d G=%d)\n", snr_db,
                  p.ber_sim, static_cast<unsigned long long>(block_errors), static_cast<unsigned long long>(slots),
                  p.ber_theory, A, seg.C, seg.K, seg.Zc, G);
      std::fflush(stdout);
    }
  }

  const auto t1 = std::chrono::steady_clock::now();
  res.elapsed_s = std::chrono::duration<double>(t1 - t0).count();
  res.throughput_mbps = res.elapsed_s > 0.0 ? static_cast<double>(total_bits_all) / res.elapsed_s / 1e6 : 0.0;
  return res;
}

}  // namespace phy::sim
