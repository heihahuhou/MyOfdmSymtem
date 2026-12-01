// phy/sim/link_ssb.cpp
#include "phy/sim/link_ssb.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <optional>
#include <stdexcept>

#include "phy/channel/awgn.h"
#include "phy/channel/delay_line.h"
#include "phy/coding/polar.h"
#include "phy/common/mathx.h"
#include "phy/common/random.h"
#include "phy/est/channel_estimation.h"
#include "phy/nr/modulation.h"
#include "phy/nr/ofdm.h"
#include "phy/nr/pbch.h"
#include "phy/nr/ssb.h"
#include "phy/sim/parallel.h"

namespace phy::sim {

namespace {
constexpr int kSsbLen = 127;
constexpr int kSsbScOffset = 56;  // PSS/SSS start subcarrier within the 240-subcarrier SSB
constexpr int kSsbSc = 240;

// Linear interpolation of h onto all subcarriers from sorted (position, estimate) pairs.
void interp_to_all(const std::vector<int>& xs, const cvec& hs, int n_total, cvec& h_all) {
  h_all.assign(static_cast<std::size_t>(n_total), cf(0.f, 0.f));
  if (xs.empty()) return;
  for (int k = 0; k < n_total; ++k) {
    // find bracketing pair
    if (k <= xs.front()) {
      h_all[static_cast<std::size_t>(k)] = hs.front();
      continue;
    }
    if (k >= xs.back()) {
      h_all[static_cast<std::size_t>(k)] = hs.back();
      continue;
    }
    std::size_t j = 1;
    while (j < xs.size() && xs[j] < k) ++j;
    const int x0 = xs[j - 1], x1 = xs[j];
    const float t = (x1 == x0) ? 0.f : static_cast<float>(k - x0) / static_cast<float>(x1 - x0);
    h_all[static_cast<std::size_t>(k)] = hs[j - 1] * (1.f - t) + hs[j] * t;
  }
}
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

  const int n_threads = resolve_threads(cfg.n_threads);

  const auto t0 = std::chrono::steady_clock::now();
  const int n_points = static_cast<int>(std::round((cfg.snr_stop_db - cfg.snr_start_db) / cfg.snr_step_db)) + 1;

  std::vector<std::int8_t> pss, sss;
  nr::pss_sequence(cfg.true_ncellid, pss);
  nr::sss_sequence(cfg.true_ncellid, sss);

  for (int ip = 0; ip < n_points; ++ip) {
    const float snr_db = cfg.snr_start_db + cfg.snr_step_db * static_cast<float>(ip);
    const float noise_var = ch::noise_var_from_snr_db(snr_db);
    const float time_noise = ch::time_noise_from_re_noise(noise_var, cfg.ofdm.n_fft);

    const bool fading = (cfg.channel != "awgn");

    std::uint64_t trials = 0, fails = 0;
    while (trials < static_cast<std::uint64_t>(cfg.min_slots)) {
      std::vector<std::uint64_t> slot_fail(static_cast<std::size_t>(kSlotChunk), 0);
      parallel_for(n_threads, kSlotChunk, [&](std::uint64_t ci) {
        const std::uint64_t slot = trials + ci;
        rnd::Rng rng(slot_seed(cfg.seed, static_cast<std::uint64_t>(ip), slot));
        nr::OfdmGrid tx_grid, rx_grid;
        cvec time_sig;
        std::optional<ch::DelayLineChannel> chan;
        if (fading)
          chan.emplace(ch::profile_from_name(cfg.channel, cfg.doppler_hz, cfg.delay_spread_ns),
                       cfg.ofdm.sample_rate_hz(), rng);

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
      slot_fail[static_cast<std::size_t>(ci)] = (r.ncellid != cfg.true_ncellid) ? 1 : 0;
      });
      for (std::uint64_t ci = 0; ci < kSlotChunk; ++ci) fails += slot_fail[static_cast<std::size_t>(ci)];
      trials += kSlotChunk;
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

SweepResult run_ssb_full_sweep(const SsbFullConfig& cfg, bool verbose) {
  const int n_sc = cfg.ofdm.occupied_sc();
  if (n_sc < kSsbSc) throw std::runtime_error("ssb_full: need >= 240 subcarriers (n_rb >= 20)");
  if (cfg.ofdm.n_sym < 4) throw std::runtime_error("ssb_full: need >= 4 OFDM symbols");

  SweepResult res;
  res.sim_type = "ssb_full";
  res.name = cfg.name;
  res.qam = "QPSK";
  res.mu = cfg.ofdm.mu;
  res.n_fft = cfg.ofdm.n_fft;
  res.n_rb = cfg.ofdm.n_rb;
  res.n_sym = cfg.ofdm.n_sym;

  const int n_threads = resolve_threads(cfg.n_threads);

  // index sets are cell-ID dependent (PBCH DM-RS shift v = Ncellid mod 4)
  std::vector<int> data_idx, dmrs_idx;
  nr::pbch_re_indices(cfg.ncellid, data_idx, dmrs_idx);

  const int v_pbch = (cfg.Lssb == 4) ? (cfg.ibar_ssb % 4) : (cfg.ibar_ssb % 8);

  const auto t0 = std::chrono::steady_clock::now();
  const int n_points = static_cast<int>(std::round((cfg.snr_stop_db - cfg.snr_start_db) / cfg.snr_step_db)) + 1;

  for (int ip = 0; ip < n_points; ++ip) {
    const float snr_db = cfg.snr_start_db + cfg.snr_step_db * static_cast<float>(ip);
    const float noise_var = ch::noise_var_from_snr_db(snr_db);
    const float time_noise = ch::time_noise_from_re_noise(noise_var, cfg.ofdm.n_fft);

    const bool fading = (cfg.channel != "awgn");

    std::uint64_t trials = 0, mib_fails = 0, cid_fails = 0;

    while (trials < static_cast<std::uint64_t>(cfg.min_slots)) {
      std::vector<std::uint64_t> slot_mib_fail(static_cast<std::size_t>(kSlotChunk), 0);
      std::vector<std::uint64_t> slot_cid_fail(static_cast<std::size_t>(kSlotChunk), 0);
      parallel_for(n_threads, kSlotChunk, [&](std::uint64_t ci) {
        const std::uint64_t slot = trials + ci;
        rnd::Rng rng(slot_seed(cfg.seed, static_cast<std::uint64_t>(ip), slot));
        nr::OfdmGrid ssb_grid, carrier_grid, rx_grid;
        cvec time_sig, dmrs_sym;
        std::optional<ch::DelayLineChannel> chan;
        if (fading)
          chan.emplace(ch::profile_from_name(cfg.channel, cfg.doppler_hz, cfg.delay_spread_ns),
                       cfg.ofdm.sample_rate_hz(), rng);

        // ---- TX ----
        bvec mib;
        rng.random_bits(mib, 24);
      bvec coded864;
      nr::bch_encode(mib.data(), cfg.sfn, cfg.hrf, cfg.Lssb, cfg.kssb, cfg.ncellid, coded864);
      nr::pbch_scramble(coded864, cfg.ncellid, v_pbch);

      cvec pbch_sym(static_cast<std::size_t>(data_idx.size()));
      nr::qam_modulate(coded864, pbch_sym.size(), nr::Qam::kQPSK, pbch_sym.data());
      nr::pbch_dmrs(cfg.ncellid, cfg.ibar_ssb, dmrs_sym);

      nr::ssb_build(cfg.ncellid, cfg.ibar_ssb, pbch_sym, dmrs_sym, ssb_grid);

      // place the SSB (240 subcarriers) into the carrier grid (centered-ish, at subcarrier 0)
      carrier_grid.resize(cfg.ofdm.n_sym, n_sc);
      for (auto& val : carrier_grid.data) val = cf(0.f, 0.f);
      for (int sym = 0; sym < 4; ++sym)
        for (int k = 0; k < kSsbSc; ++k) carrier_grid.at(sym, k) = ssb_grid.at(sym, k);

      nr::ofdm_modulate(cfg.ofdm, carrier_grid, time_sig);
      if (fading) chan->process(time_sig);
      ch::add_awgn(time_sig, time_noise, rng);
      nr::ofdm_demodulate(cfg.ofdm, time_sig, rx_grid);

      // ---- RX: cell search ----
      cvec pss_rx(static_cast<std::size_t>(kSsbLen)), sss_rx(static_cast<std::size_t>(kSsbLen));
      for (int i = 0; i < kSsbLen; ++i) {
        pss_rx[static_cast<std::size_t>(i)] = rx_grid.at(0, kSsbScOffset + i);
        sss_rx[static_cast<std::size_t>(i)] = rx_grid.at(2, kSsbScOffset + i);
      }
      const nr::CellIdResult cid = nr::ssb_detect_cell_id(pss_rx, sss_rx);
      if (cid.ncellid != cfg.ncellid) {
        slot_cid_fail[static_cast<std::size_t>(ci)] = 1;
        slot_mib_fail[static_cast<std::size_t>(ci)] = 1;  // without the cell ID the MIB cannot be descrambled
        return;
      }

      // ---- RX: PBCH channel estimation from DM-RS (per symbol, then interpolate) ----
      std::vector<cvec> h_sym(4);
      for (int sym = 1; sym < 4; ++sym) {
        std::vector<int> xs;
        cvec hs;
        for (std::size_t i = 0; i < dmrs_idx.size(); ++i) {
          const int s = dmrs_idx[i] / kSsbSc, k = dmrs_idx[i] % kSsbSc;
          if (s != sym) continue;
          const cf rx = rx_grid.at(s, k);
          xs.push_back(k);
          hs.push_back(rx / dmrs_sym[i]);
        }
        if (xs.empty()) continue;
        // smooth the noisy LS estimates (channel is smooth in frequency), then interpolate
        cvec hs_smooth;
        est::moving_average_frequency(hs, 5, hs_smooth);
        interp_to_all(xs, hs_smooth, kSsbSc, h_sym[static_cast<std::size_t>(sym)]);
      }

      // ---- RX: equalize + soft demod ----
      std::vector<float> llr(static_cast<std::size_t>(data_idx.size()) * 2);
      std::size_t bitpos = 0;
      for (std::size_t i = 0; i < data_idx.size(); ++i) {
        const int sym = data_idx[i] / kSsbSc, k = data_idx[i] % kSsbSc;
        const cf h = h_sym[static_cast<std::size_t>(sym)].empty() ? cf(1.f, 0.f) : h_sym[static_cast<std::size_t>(sym)][static_cast<std::size_t>(k)];
        const float h2 = std::max(std::norm(h), 1e-6f);
        // UNBIASED (noise-whitening) equalizer: divide the MMSE output by alpha = h2/(h2+sigma2),
        // i.e. ZF. The matching post-equalization noise variance is sigma2/h2. Using the biased
        // MMSE output together with the ZF variance (a small-SNR inconsistency) destroys the
        // PBCH LLRs well below ~0 dB.
        const cf eq = std::conj(h) * rx_grid.at(sym, k) / h2;
        const float nv = noise_var / h2;
        nr::qam_llr(&eq, 1, nr::Qam::kQPSK, nv, &llr[bitpos], nr::BitOrder::kBlockI);
        bitpos += 2;
      }

      // ---- RX: PBCH descramble + BCH decode ----
      nr::pbch_descramble_llr(llr, cfg.ncellid, v_pbch);
      bvec aBar, mib_out;
      const bool ok = nr::bch_decode(llr.data(), cfg.Lssb, cfg.ncellid, aBar, mib_out);
      slot_mib_fail[static_cast<std::size_t>(ci)] = (!ok || mib_out != mib) ? 1 : 0;
      });
      for (std::uint64_t ci = 0; ci < kSlotChunk; ++ci) {
        mib_fails += slot_mib_fail[static_cast<std::size_t>(ci)];
        cid_fails += slot_cid_fail[static_cast<std::size_t>(ci)];
      }
      trials += kSlotChunk;
    }

    SweepPoint p;
    p.snr_db = snr_db;
    p.errors = mib_fails;
    p.bits = trials;
    p.ber_sim = trials ? static_cast<double>(mib_fails) / static_cast<double>(trials) : 0.0;
    p.ber_theory = trials ? static_cast<double>(cid_fails) / static_cast<double>(trials) : 0.0;  // cell-ID failure rate
    res.points.push_back(p);
    if (verbose) {
      std::printf("  SNR %6.2f dB : MIB-fail=%.4e  cid-fail=%.4e  fails=%llu/%llu\n", snr_db, p.ber_sim, p.ber_theory,
                  static_cast<unsigned long long>(mib_fails), static_cast<unsigned long long>(trials));
      std::fflush(stdout);
    }
  }

  const auto t1 = std::chrono::steady_clock::now();
  res.elapsed_s = std::chrono::duration<double>(t1 - t0).count();
  res.throughput_mbps = 0.0;
  return res;
}

}  // namespace phy::sim
