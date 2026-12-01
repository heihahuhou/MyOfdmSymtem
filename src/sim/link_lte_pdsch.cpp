// phy/sim/link_lte_pdsch.cpp
#include "phy/sim/link_lte_pdsch.h"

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
#include "phy/est/channel_estimation.h"
#include "phy/lte/ofdm.h"
#include "phy/lte/pdsch.h"
#include "phy/nr/modulation.h"
#include "phy/sim/parallel.h"

namespace phy::sim {

namespace {

// Linear interpolation of a CRS estimate across subcarriers for one symbol.
void interp_symbol(const std::vector<int>& ks, const cvec& hs, int n_sc, cvec& out) {
  out.assign(static_cast<std::size_t>(n_sc), cf(0.f, 0.f));
  if (ks.empty()) return;
  for (int k = 0; k < n_sc; ++k) {
    if (k <= ks.front()) { out[static_cast<std::size_t>(k)] = hs.front(); continue; }
    if (k >= ks.back()) { out[static_cast<std::size_t>(k)] = hs.back(); continue; }
    std::size_t j = 1;
    while (j < ks.size() && ks[j] < k) ++j;
    const float denom = static_cast<float>(std::max(ks[j] - ks[j - 1], 1));
    const float t = static_cast<float>(k - ks[j - 1]) / denom;
    out[static_cast<std::size_t>(k)] = hs[j - 1] * (1.f - t) + hs[j] * t;
  }
}

}  // namespace

SweepResult run_lte_pdsch_sweep(const LtePdschConfig& cfg, bool verbose) {
  const phy::lte::LteOfdmParams p = phy::lte::lte_ofdm_params(cfg.ofdm.n_rb, false);
  const int n_sc = p.occupied_sc();
  const int n_sym = p.n_sym();
  const int Qm = nr::qam_bits(cfg.qam);

  std::vector<int> crsIdx;
  cvec crsSym;
  phy::lte::lte_crs_port0(p, cfg.n_cell_id, crsIdx, crsSym);

  std::vector<int> pdschIdx;
  phy::lte::lte_pdsch_re_indices(p, cfg.n_cell_id, cfg.n_pdcch_sym, pdschIdx);

  const int G = static_cast<int>(pdschIdx.size()) * Qm;  // coded bits available
  const coding::LteSegInfo seg = coding::lte_seg_info(cfg.tbs + 24);
  const int Gsym = G / Qm;

  SweepResult res;
  res.sim_type = "lte_pdsch";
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

      // per-block rate matching length
      std::vector<int> Eblk(blocks.size());
      {
        const int C = static_cast<int>(blocks.size());
        const int base = Gsym / C, rem = Gsym % C;
        for (int c = 0; c < C; ++c) Eblk[static_cast<std::size_t>(c)] = Qm * (base + (c < rem ? 1 : 0));
      }

      bvec coded;
      coded.reserve(static_cast<std::size_t>(G));
      for (std::size_t c = 0; c < blocks.size(); ++c) {
        // fillers (-1) are transmitted as 0
        bvec info;
        info.reserve(blocks[c].size());
        for (std::int8_t b : blocks[c]) info.push_back(static_cast<std::uint8_t>(b == 1 ? 1 : 0));
        bvec d3;
        coding::turbo_encode(info.data(), static_cast<int>(info.size()), d3);
        bvec rm;
        std::vector<std::int8_t> d3s(d3.begin(), d3.end());
        coding::lte_rate_match_turbo(d3s, Eblk[c], 0, rm);
        coded.insert(coded.end(), rm.begin(), rm.end());
      }

      phy::lte::lte_pdsch_scramble(coded, cfg.rnti, 0, 0);

      cvec modSym(static_cast<std::size_t>(pdschIdx.size()));
      nr::qam_modulate(coded, modSym.size(), cfg.qam, modSym.data(), cfg.bit_order);

      tx_grid.resize(n_sym, n_sc);
      for (std::size_t i = 0; i < pdschIdx.size(); ++i)
        tx_grid.at(pdschIdx[i] / n_sc, pdschIdx[i] % n_sc) = modSym[i];
      for (std::size_t i = 0; i < crsIdx.size(); ++i)
        tx_grid.at(crsIdx[i] / n_sc, crsIdx[i] % n_sc) = crsSym[i];

      phy::lte::lte_ofdm_modulate(p, tx_grid, time_sig);
      if (fading) chan->process(time_sig);
      ch::add_awgn(time_sig, time_noise, rng);
      phy::lte::lte_ofdm_demodulate(p, time_sig, rx_grid);

      // ---- RX: CRS-based channel estimation ----
      // group CRS by symbol, LS, smooth, interpolate across subcarriers
      std::vector<std::vector<int>> ks(static_cast<std::size_t>(n_sym));
      std::vector<cvec> hs(static_cast<std::size_t>(n_sym));
      for (std::size_t i = 0; i < crsIdx.size(); ++i) {
        const int l = crsIdx[i] / n_sc, k = crsIdx[i] % n_sc;
        ks[static_cast<std::size_t>(l)].push_back(k);
        hs[static_cast<std::size_t>(l)].push_back(rx_grid.at(l, k) / crsSym[i]);
      }
      std::vector<cvec> h_sym(static_cast<std::size_t>(n_sym));
      std::vector<int> estSymbols;
      for (int l = 0; l < n_sym; ++l) {
        if (ks[static_cast<std::size_t>(l)].empty()) continue;
        estSymbols.push_back(l);
        // smooth the noisy per-pilot LS estimates before interpolating (several dB)
        cvec smoothed;
        est::moving_average_frequency(hs[static_cast<std::size_t>(l)], 5, smoothed);
        interp_symbol(ks[static_cast<std::size_t>(l)], smoothed, n_sc, h_sym[static_cast<std::size_t>(l)]);
      }
      // symbols without CRS inherit the nearest estimated symbol
      for (int l = 0; l < n_sym; ++l) {
        if (!h_sym[static_cast<std::size_t>(l)].empty()) continue;
        int best = estSymbols.empty() ? -1 : estSymbols.front();
        int bestD = 1 << 30;
        for (int s : estSymbols) {
          const int d = std::abs(s - l);
          if (d < bestD) { bestD = d; best = s; }
        }
        if (best >= 0) h_sym[static_cast<std::size_t>(l)] = h_sym[static_cast<std::size_t>(best)];
      }

      // ---- RX: equalize + soft demod ----
      std::vector<float> llr(static_cast<std::size_t>(G));
      std::size_t bitpos = 0;
      for (int lin : pdschIdx) {
        const int l = lin / n_sc, k = lin % n_sc;
        const cf h = h_sym[static_cast<std::size_t>(l)][static_cast<std::size_t>(k)];
        const float h2 = std::max(std::norm(h), 1e-6f);
        const cf eq = std::conj(h) * rx_grid.at(l, k) / h2;  // unbiased (ZF)
        nr::qam_llr(&eq, 1, cfg.qam, noise_var / h2, &llr[bitpos], cfg.bit_order);
        bitpos += static_cast<std::size_t>(Qm);
      }
      phy::lte::lte_pdsch_descramble_llr(llr, cfg.rnti, 0, 0);

      // ---- RX: rate recovery + turbo decode ----
      std::vector<std::vector<std::int8_t>> rxBlocks;
      std::size_t offset = 0;
      for (std::size_t c = 0; c < blocks.size(); ++c) {
        const int E = Eblk[c];
        const int K = static_cast<int>(blocks[c].size());
        const int D = K + 4;  // sub-block length including the 4 trellis-termination bits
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

        // <NULL> fillers are not real information: force them to 0 in the recovered block
        std::vector<std::int8_t> blk(dec.begin(), dec.end());
        for (std::size_t i3 = 0; i3 < blocks[c].size(); ++i3)
          if (blocks[c][i3] == -1) blk[i3] = 0;
        rxBlocks.push_back(std::move(blk));
      }

      // de-segment (block CRCs) + transport-block CRC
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
      std::printf("  SNR %6.2f dB : BLER=%.4e  err=%llu/%llu  (C=%d K+=%d K-=%d  TBS=%d  G=%d)\n", snr_db,
                  sp.ber_sim, static_cast<unsigned long long>(bler), static_cast<unsigned long long>(trials), seg.C,
                  seg.K_plus, seg.K_minus, cfg.tbs, G);
      std::fflush(stdout);
    }
  }

  const auto t1 = std::chrono::steady_clock::now();
  res.elapsed_s = std::chrono::duration<double>(t1 - t0).count();
  res.throughput_mbps = 0.0;
  return res;
}

}  // namespace phy::sim
