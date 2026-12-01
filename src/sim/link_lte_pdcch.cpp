// phy/sim/link_lte_pdcch.cpp
#include "phy/sim/link_lte_pdcch.h"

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
#include "phy/lte/ctrl.h"
#include "phy/lte/ofdm.h"
#include "phy/lte/pdsch.h"
#include "phy/nr/modulation.h"
#include "phy/sim/parallel.h"

namespace phy::sim {

namespace {

// Build the control-region REG list once, then compute the RE list for `al` CCEs starting
// at CCE `cce_start` via the 36.211 6.8.5 mapping (32-column interleaver + N_cell_id cyclic
// shift, PCFICH/PHICH REGs excluded). `regs`/`pcfich_regs`/`phich_regs` are filled by the
// first call; subsequent calls reuse them.
void cce_re_list(const phy::lte::LteOfdmParams& p, int n_cell_id, int n_pdcch_sym,
                 std::vector<std::vector<int>>& regs, std::vector<int>& pcfich_regs,
                 std::vector<int>& phich_regs, int cce_start, int al, std::vector<int>& re) {
  phy::lte::lte_pdcch_reg_indices(p, n_cell_id, n_pdcch_sym, regs, pcfich_regs, phich_regs, cce_start, al, re);
}

}  // namespace

SweepResult run_lte_pdcch_sweep(const LtePdcchConfig& cfg, bool verbose) {
  const phy::lte::LteOfdmParams p = phy::lte::lte_ofdm_params(cfg.ofdm.n_rb, false);
  const int n_sc = p.occupied_sc();
  const int n_sym = p.n_sym();

  std::vector<std::vector<int>> regs;
  std::vector<int> pcfich_regs, phich_regs;
  std::vector<int> dummy_re;
  phy::lte::lte_pdcch_reg_indices(p, cfg.n_cell_id, cfg.n_pdcch_sym, regs, pcfich_regs, phich_regs, 0, 1, dummy_re);
  const int n_free_regs = static_cast<int>(regs.size()) - static_cast<int>(pcfich_regs.size()) -
                          static_cast<int>(phich_regs.size());
  const int total_cces = n_free_regs / 9;
  if (total_cces < cfg.true_al)
    throw std::runtime_error("lte_pdcch: control region too small for the aggregation level");

  SweepResult res;
  res.sim_type = "lte_pdcch";
  res.name = cfg.name;
  res.qam = "QPSK";
  res.mu = 0;
  res.n_fft = p.n_fft;
  res.n_rb = cfg.ofdm.n_rb;
  res.n_sym = n_sym;

  const int n_threads = resolve_threads(cfg.n_threads);

  // All candidate RE sets are deterministic and shared read-only by the workers.
  std::vector<int> reTrue;
  cce_re_list(p, cfg.n_cell_id, cfg.n_pdcch_sym, regs, pcfich_regs, phich_regs, 0, cfg.true_al, reTrue);
  if (static_cast<int>(reTrue.size()) * 2 != cfg.true_al * 9 * 4 * 2)
    throw std::runtime_error("lte_pdcch: RE/bit count mismatch");
  std::vector<std::vector<int>> re_by_al(9);
  for (int al : {1, 2, 4, 8})
    if (al <= total_cces)
      cce_re_list(p, cfg.n_cell_id, cfg.n_pdcch_sym, regs, pcfich_regs, phich_regs, 0, al, re_by_al[static_cast<std::size_t>(al)]);

  std::vector<int> crsIdx;
  cvec crsSym;
  phy::lte::lte_crs_port0(p, cfg.n_cell_id, crsIdx, crsSym);

  const int Etrue = cfg.true_al * 9 * 4 * 2;  // 72 bits per CCE

  const auto t0 = std::chrono::steady_clock::now();
  const int n_points = static_cast<int>(std::round((cfg.snr_stop_db - cfg.snr_start_db) / cfg.snr_step_db)) + 1;

  for (int ip = 0; ip < n_points; ++ip) {
    const float snr_db = cfg.snr_start_db + cfg.snr_step_db * static_cast<float>(ip);
    const float noise_var = ch::noise_var_from_snr_db(snr_db);
    const float time_noise = noise_var / static_cast<float>(p.n_fft);

    const bool fading = (cfg.channel != "awgn");

    std::uint64_t trials = 0, miss = 0;

    while (trials < static_cast<std::uint64_t>(cfg.min_slots)) {
      std::vector<std::uint64_t> slot_miss(static_cast<std::size_t>(kSlotChunk), 0);
      parallel_for(n_threads, kSlotChunk, [&](std::uint64_t ci) {
        const std::uint64_t slot = trials + ci;
        rnd::Rng rng(slot_seed(cfg.seed, static_cast<std::uint64_t>(ip), slot));
        phy::lte::LteGrid tx_grid, rx_grid;
        cvec time_sig;
        std::optional<ch::DelayLineChannel> chan;
        if (fading)
          chan.emplace(ch::profile_from_name(cfg.channel, cfg.doppler_hz, cfg.delay_spread_ns),
                       p.sample_rate_hz(), rng);

        // ---- TX ----
        bvec dci;
        rng.random_bits(dci, static_cast<std::size_t>(cfg.dci_len));
      bvec cw;
      phy::lte::lte_dci_encode(dci.data(), cfg.dci_len, cfg.rnti, Etrue, cw);
      phy::lte::lte_pdcch_scramble(cw, cfg.n_cell_id, 0);

      cvec sym(static_cast<std::size_t>(cw.size()) / 2);
      nr::qam_modulate(cw, sym.size(), nr::Qam::kQPSK, sym.data());

      tx_grid.resize(n_sym, n_sc);
      for (std::size_t i = 0; i < sym.size(); ++i)
        tx_grid.at(reTrue[i] / n_sc, reTrue[i] % n_sc) = sym[i];
      for (std::size_t i = 0; i < crsIdx.size(); ++i)
        tx_grid.at(crsIdx[i] / n_sc, crsIdx[i] % n_sc) = crsSym[i];

      phy::lte::lte_ofdm_modulate(p, tx_grid, time_sig);
      if (fading) chan->process(time_sig);
      ch::add_awgn(time_sig, time_noise, rng);
      phy::lte::lte_ofdm_demodulate(p, time_sig, rx_grid);

      // ---- RX: CRS channel estimation (whole grid, smoothed) ----
      std::vector<std::vector<int>> ks(static_cast<std::size_t>(n_sym));
      std::vector<cvec> hs(static_cast<std::size_t>(n_sym));
      for (std::size_t i = 0; i < crsIdx.size(); ++i) {
        const int l = crsIdx[i] / n_sc, k = crsIdx[i] % n_sc;
        ks[static_cast<std::size_t>(l)].push_back(k);
        hs[static_cast<std::size_t>(l)].push_back(rx_grid.at(l, k) / crsSym[i]);
      }
      std::vector<cvec> hSym(static_cast<std::size_t>(n_sym));
      for (int l = 0; l < n_sym; ++l) {
        if (ks[static_cast<std::size_t>(l)].empty()) continue;
        cvec sm;
        est::moving_average_frequency(hs[static_cast<std::size_t>(l)], 5, sm);
        // interpolate across subcarriers
        cvec& out = hSym[static_cast<std::size_t>(l)];
        out.assign(static_cast<std::size_t>(n_sc), cf(1.f, 0.f));
        const std::vector<int>& xx = ks[static_cast<std::size_t>(l)];
        for (int k = 0; k < n_sc; ++k) {
          if (k <= xx.front()) { out[static_cast<std::size_t>(k)] = sm.front(); continue; }
          if (k >= xx.back()) { out[static_cast<std::size_t>(k)] = sm.back(); continue; }
          std::size_t j = 1;
          while (j < xx.size() && xx[j] < k) ++j;
          const float t = static_cast<float>(k - xx[j - 1]) / static_cast<float>(std::max(xx[j] - xx[j - 1], 1));
          out[static_cast<std::size_t>(k)] = sm[j - 1] * (1.f - t) + sm[j] * t;
        }
      }
      // symbols without CRS (l >= 1 in this configuration) reuse symbol 0's estimate
      for (int l = 0; l < n_sym; ++l)
        if (hSym[static_cast<std::size_t>(l)].empty()) hSym[static_cast<std::size_t>(l)] = hSym[0];

      // ---- RX: blind search over aggregation levels ----
      bool found = false;
      for (int al : {1, 2, 4, 8}) {
        if (al > total_cces) continue;
        const std::vector<int>& re = re_by_al[static_cast<std::size_t>(al)];
        const int E = static_cast<int>(re.size()) * 2;
        std::vector<float> llr(static_cast<std::size_t>(E));
        std::size_t bitpos = 0;
        for (int lin : re) {
          const int l = lin / n_sc, k = lin % n_sc;
          const cf h = hSym[static_cast<std::size_t>(l)][static_cast<std::size_t>(k)];
          const float h2 = std::max(std::norm(h), 1e-6f);
          const cf eq = std::conj(h) * rx_grid.at(l, k) / h2;
          nr::qam_llr(&eq, 1, nr::Qam::kQPSK, noise_var / h2, &llr[bitpos], nr::BitOrder::kBlockI);
          bitpos += 2;
        }
        phy::lte::lte_pdcch_descramble_llr(llr, cfg.n_cell_id, 0);

        bvec out;
        if (phy::lte::lte_dci_decode(llr.data(), E, cfg.rnti, cfg.dci_len, out)) {
          found = true;
          break;
        }
      }
      if (!found) slot_miss[static_cast<std::size_t>(ci)] = 1;
      });
      for (std::uint64_t ci = 0; ci < kSlotChunk; ++ci) miss += slot_miss[static_cast<std::size_t>(ci)];
      trials += kSlotChunk;
    }

    SweepPoint sp;
    sp.snr_db = snr_db;
    sp.errors = miss;
    sp.bits = trials;
    sp.ber_sim = trials ? static_cast<double>(miss) / static_cast<double>(trials) : 0.0;
    sp.ber_theory = 0.0;
    res.points.push_back(sp);
    if (verbose) {
      std::printf("  SNR %6.2f dB : miss=%.4e  (%d/%d)  (AL=%d, REGs=%d, CCEs=%d, DCI=%d bits)\n", snr_db,
                  sp.ber_sim, static_cast<int>(miss), static_cast<int>(trials), cfg.true_al,
                  static_cast<int>(regs.size()), total_cces, cfg.dci_len);
      std::fflush(stdout);
    }
  }

  const auto t1 = std::chrono::steady_clock::now();
  res.elapsed_s = std::chrono::duration<double>(t1 - t0).count();
  res.throughput_mbps = 0.0;
  return res;
}

}  // namespace phy::sim
