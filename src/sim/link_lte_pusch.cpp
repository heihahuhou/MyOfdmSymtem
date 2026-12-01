// phy/sim/link_lte_pusch.cpp
#include "phy/sim/link_lte_pusch.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <optional>
#include <stdexcept>

#include "phy/channel/awgn.h"
#include "phy/channel/delay_line.h"
#include "phy/coding/crc.h"
#include "phy/coding/lte_segment.h"
#include "phy/coding/turbo.h"
#include "phy/common/mathx.h"
#include "phy/common/random.h"
#include "phy/dsp/fft.h"
#include "phy/est/channel_estimation.h"
#include "phy/lte/ofdm.h"
#include "phy/lte/ul.h"
#include "phy/nr/modulation.h"
#include "phy/sim/parallel.h"

namespace phy::sim {

namespace {

// DM-RS occupies symbol 3 of each slot (normal CP), i.e. l = 3 and l = 10.
bool is_dmrs_symbol(int l, bool extended_cp) { return extended_cp ? (l == 2 || l == 8) : (l == 3 || l == 10); }

}  // namespace

SweepResult run_lte_pusch_sweep(const LtePuschConfig& cfg, bool verbose) {
  const bool extendedCp = false;
  const phy::lte::LteOfdmParams p = phy::lte::lte_ofdm_params(cfg.ofdm.n_rb, extendedCp);
  const int Msc = p.occupied_sc();
  const int n_sym = p.n_sym();
  const int Qm = nr::qam_bits(cfg.qam);

  int n_data_sym = 0;
  for (int l = 0; l < n_sym; ++l)
    if (!is_dmrs_symbol(l, extendedCp)) ++n_data_sym;

  const int G = n_data_sym * Msc * Qm;  // coded bits the allocation can carry

  phy::lte::LtePuschConfig ulCfg;
  ulCfg.n_cell_id = cfg.n_cell_id;
  ulCfg.cyclic_shift = cfg.cyclic_shift;
  ulCfg.hopping = "Off";
  cvec dmrsSym;
  std::vector<phy::lte::PuschDmrsSlotInfo> dmrsInfo;
  phy::lte::lte_pusch_dmrs(ulCfg, cfg.ofdm.n_rb, 0, dmrsSym, dmrsInfo);

  const coding::LteSegInfo seg = coding::lte_seg_info(cfg.tbs + 24);

  SweepResult res;
  res.sim_type = "lte_pusch";
  res.name = cfg.name;
  res.qam = nr::qam_to_string(cfg.qam);
  res.mu = 0;
  res.n_fft = p.n_fft;
  res.n_rb = cfg.ofdm.n_rb;
  res.n_sym = n_sym;

  const int n_threads = resolve_threads(cfg.n_threads);

  const auto t0 = std::chrono::steady_clock::now();
  const int n_points = static_cast<int>(std::round((cfg.snr_stop_db - cfg.snr_start_db) / cfg.snr_step_db)) + 1;

  for (int ip = 0; ip < n_points; ++ip) {
    const float snr_db = cfg.snr_start_db + cfg.snr_step_db * static_cast<float>(ip);
    const float noise_var = ch::noise_var_from_snr_db(snr_db);
    const float time_noise = noise_var / static_cast<float>(p.n_fft);

    const bool fading = (cfg.channel != "awgn");

    std::uint64_t trials = 0, bler = 0;

    while (trials < static_cast<std::uint64_t>(cfg.min_slots)) {
      std::vector<std::uint64_t> slot_err(static_cast<std::size_t>(kSlotChunk), 0);
      parallel_for(n_threads, kSlotChunk, [&](std::uint64_t ci) {
        const std::uint64_t slot = trials + ci;
        rnd::Rng rng(slot_seed(cfg.seed, static_cast<std::uint64_t>(ip), slot));
        phy::lte::LteGrid tx_grid, rx_grid;
        cvec time_sig;
        std::vector<cvec> h_sym(static_cast<std::size_t>(n_sym));
        dsp::Fft dft(static_cast<std::size_t>(Msc));
        // Independent channel realization per slot (block fading).
        std::optional<ch::DelayLineChannel> chan;
        if (fading)
          chan.emplace(ch::profile_from_name(cfg.channel, cfg.doppler_hz, cfg.delay_spread_ns), p.sample_rate_hz(), rng);

        // ---- TX ----
        bvec tb;
        rng.random_bits(tb, static_cast<std::size_t>(cfg.tbs));
      bvec withCrc = tb;
      coding::crc_append(withCrc, coding::CrcType::CRC24A);

      std::vector<std::vector<std::int8_t>> blocks;
      coding::lte_segment(withCrc, blocks);

      std::vector<int> Eblk(blocks.size());
      {
        const int C = static_cast<int>(blocks.size());
        const int base = G / C, rem = G % C;
        for (int c = 0; c < C; ++c) Eblk[static_cast<std::size_t>(c)] = base + (c < rem ? 1 : 0);
      }

      bvec coded;
      coded.reserve(static_cast<std::size_t>(G));
      for (std::size_t c = 0; c < blocks.size(); ++c) {
        bvec info;
        info.reserve(blocks[c].size());
        for (std::int8_t b : blocks[c]) info.push_back(static_cast<std::uint8_t>(b == 1 ? 1 : 0));
        bvec d3;
        coding::turbo_encode(info.data(), static_cast<int>(info.size()), d3);
        std::vector<std::int8_t> d3s(d3.begin(), d3.end());
        bvec rm;
        coding::lte_rate_match_turbo(d3s, Eblk[c], 0, rm);
        coded.insert(coded.end(), rm.begin(), rm.end());
      }
      phy::lte::lte_pusch_scramble(coded, cfg.rnti, 0, 0);

      cvec modSym(static_cast<std::size_t>(n_data_sym * Msc));
      nr::qam_modulate(coded, modSym.size(), cfg.qam, modSym.data(), cfg.bit_order);

      // build the SC-FDMA grid: DFT-spread data symbols, DMRS mapped directly
      tx_grid.resize(n_sym, Msc);
      {
        std::size_t s = 0;
        std::vector<cf> buf(static_cast<std::size_t>(Msc));
        const float scale = 1.f / std::sqrt(static_cast<float>(Msc));
        for (int l = 0; l < n_sym; ++l) {
          if (is_dmrs_symbol(l, extendedCp)) {
            const int slot = l / p.slot_symbols();
            for (int k = 0; k < Msc; ++k)
              tx_grid.at(l, k) = dmrsSym[static_cast<std::size_t>(slot) * static_cast<std::size_t>(Msc) + static_cast<std::size_t>(k)];
            continue;
          }
          for (int k = 0; k < Msc; ++k) buf[static_cast<std::size_t>(k)] = modSym[s++];
          dft.forward(buf.data());
          for (int k = 0; k < Msc; ++k) tx_grid.at(l, k) = buf[static_cast<std::size_t>(k)] * scale;
        }
      }

      phy::lte::lte_ofdm_modulate(p, tx_grid, time_sig);
      if (fading) chan->process(time_sig);
      ch::add_awgn(time_sig, time_noise, rng);
      phy::lte::lte_ofdm_demodulate(p, time_sig, rx_grid);

      // ---- RX: DM-RS channel estimation (all subcarriers carry DM-RS) ----
      // Frequency smoothing is essential: an unsmoothed LS estimate carries a full symbol-RE
      // of estimation noise, which costs several dB at the operating point.
      for (int l = 0; l < n_sym; ++l) {
        if (!is_dmrs_symbol(l, extendedCp)) continue;
        const int slot = l / p.slot_symbols();
        cvec raw(static_cast<std::size_t>(Msc));
        for (int k = 0; k < Msc; ++k) {
          const cf ref = dmrsSym[static_cast<std::size_t>(slot) * static_cast<std::size_t>(Msc) + static_cast<std::size_t>(k)];
          raw[static_cast<std::size_t>(k)] = rx_grid.at(l, k) / ref;
        }
        cvec& h = h_sym[static_cast<std::size_t>(l)];
        est::moving_average_frequency(raw, 5, h);
      }
      // data symbols inherit the nearest DM-RS symbol estimate
      for (int l = 0; l < n_sym; ++l) {
        if (is_dmrs_symbol(l, extendedCp)) continue;
        int best = 0, bestD = 1 << 30;
        for (int s2 = 0; s2 < n_sym; ++s2) {
          if (!is_dmrs_symbol(s2, extendedCp)) continue;
          const int d = std::abs(s2 - l);
          if (d < bestD) { bestD = d; best = s2; }
        }
        h_sym[static_cast<std::size_t>(l)] = h_sym[static_cast<std::size_t>(best)];
      }

      // ---- RX: per-subcarrier equalization, then IDFT back to symbols ----
      std::vector<float> llr(static_cast<std::size_t>(G));
      std::size_t bitpos = 0;
      std::vector<cf> eq(static_cast<std::size_t>(Msc));
      std::vector<float> nvbuf(static_cast<std::size_t>(Msc));
      const float scaleOut = std::sqrt(static_cast<float>(Msc));
      for (int l = 0; l < n_sym; ++l) {
        if (is_dmrs_symbol(l, extendedCp)) continue;
        const cvec& h = h_sym[static_cast<std::size_t>(l)];
        float nvAvg = 0.f;
        for (int k = 0; k < Msc; ++k) {
          const float h2 = std::max(std::norm(h[static_cast<std::size_t>(k)]), 1e-6f);
          eq[static_cast<std::size_t>(k)] = std::conj(h[static_cast<std::size_t>(k)]) * rx_grid.at(l, k) / h2;
          nvbuf[static_cast<std::size_t>(k)] = noise_var / h2;
          nvAvg += nvbuf[static_cast<std::size_t>(k)];
        }
        nvAvg /= static_cast<float>(Msc);
        dft.inverse(eq.data());  // includes 1/M
        for (int k = 0; k < Msc; ++k) {
          const cf sym = eq[static_cast<std::size_t>(k)] * scaleOut;  // -> (1/sqrt(M)) * IDFT
          nr::qam_llr(&sym, 1, cfg.qam, nvAvg, &llr[bitpos], cfg.bit_order);
          bitpos += static_cast<std::size_t>(Qm);
        }
      }
      phy::lte::lte_pusch_descramble_llr(llr, cfg.rnti, 0, 0);

      // ---- RX: rate recovery + turbo decode ----
      std::vector<std::vector<std::int8_t>> rxBlocks;
      std::size_t offset = 0;
      for (std::size_t c = 0; c < blocks.size(); ++c) {
        const int E = Eblk[c];
        const int K = static_cast<int>(blocks[c].size());
        const int D = K + 4;
        std::vector<float> d3llr;
        coding::lte_rate_recover_turbo(&llr[offset], E, D, 0, d3llr);
        offset += static_cast<std::size_t>(E);

        std::vector<float> lsys(static_cast<std::size_t>(D)), lp1(static_cast<std::size_t>(D)), lp2(static_cast<std::size_t>(D));
        for (int i3 = 0; i3 < D; ++i3) {
          lsys[static_cast<std::size_t>(i3)] = d3llr[static_cast<std::size_t>(i3)];
          lp1[static_cast<std::size_t>(i3)] = d3llr[static_cast<std::size_t>(D + i3)];
          lp2[static_cast<std::size_t>(i3)] = d3llr[static_cast<std::size_t>(2 * D + i3)];
        }
        bvec dec;
        coding::turbo_decode_bits(lsys.data(), lp1.data(), lp2.data(), K, cfg.max_iter, dec);
        std::vector<std::int8_t> blk(dec.begin(), dec.end());
        for (std::size_t i3 = 0; i3 < blocks[c].size(); ++i3)
          if (blocks[c][i3] == -1) blk[i3] = 0;
        rxBlocks.push_back(std::move(blk));
      }

      bvec tbOut;
      bool ok = coding::lte_desegment(rxBlocks, tbOut);
      if (ok && !coding::crc_check(tbOut, coding::CrcType::CRC24A)) ok = false;
      if (!ok || tbOut.size() != withCrc.size() ||
          !std::equal(tbOut.begin(), tbOut.end() - 24, tb.begin()))
        slot_err[static_cast<std::size_t>(ci)] = 1;
      });
      for (std::uint64_t ci = 0; ci < kSlotChunk; ++ci) bler += slot_err[static_cast<std::size_t>(ci)];
      trials += kSlotChunk;
    }

    SweepPoint sp;
    sp.snr_db = snr_db;
    sp.errors = bler;
    sp.bits = trials;
    sp.ber_sim = trials ? static_cast<double>(bler) / static_cast<double>(trials) : 0.0;
    sp.ber_theory = 0.0;
    res.points.push_back(sp);
    if (verbose) {
      std::printf("  SNR %6.2f dB : BLER=%.4e  err=%llu/%llu  (SC-FDMA, C=%d K+=%d, TBS=%d, G=%d)\n", snr_db,
                  sp.ber_sim, static_cast<unsigned long long>(bler), static_cast<unsigned long long>(trials), seg.C,
                  seg.K_plus, cfg.tbs, G);
      std::fflush(stdout);
    }
  }

  const auto t1 = std::chrono::steady_clock::now();
  res.elapsed_s = std::chrono::duration<double>(t1 - t0).count();
  res.throughput_mbps = 0.0;
  return res;
}

}  // namespace phy::sim
