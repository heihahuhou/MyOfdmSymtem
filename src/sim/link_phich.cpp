// phy/sim/link_phich.cpp
// LTE PHICH link-level simulation (TS 36.211 6.9), single antenna port, one subframe.
//
// Per subframe, every configured PHICH generates its 12 symbols (lte_phich), which are
// summed per group onto the group's 12 REs (clause 6.9.3: "the sum is over all PHICHs in the
// PHICH group"). The group REGs are placed via lte_phich_reg_indices; CRS (port 0) is added;
// the subframe passes through CP-OFDM -> channel -> AWGN -> CP-OFDM demodulation. At the
// receiver, the CRS gives a per-symbol channel estimate; each PHICH is decoded by
// equalising its 12 REs, descrambling, and despreading with its orthogonal sequence, and the
// HI bit is recovered from the sign of the real (I branch) or imaginary (Q branch) part.
#include "phy/sim/link_phich.h"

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
#include "phy/nr/sequence.h"
#include "phy/sim/parallel.h"

namespace phy::sim {

namespace {

// Parse the PHICH resource factor Ng ("1/6", "1/2", "1", "2") into a numerator/denominator.
void parse_ng(const std::string& s, int& num, int& den) {
  const auto slash = s.find('/');
  if (slash == std::string::npos) {
    num = std::stoi(s);
    den = 1;
  } else {
    num = std::stoi(s.substr(0, slash));
    den = std::stoi(s.substr(slash + 1));
  }
}

// N_group^PHICH = ceil(Ng * N_RB / 8) for normal CP, ceil(Ng * N_RB / 8) * 2 for extended
// CP (36.211 clause 6.9). Ng in {1/6, 1/2, 1, 2}.
int phich_n_groups(const PhichConfig& cfg) {
  int num = 0, den = 0;
  parse_ng(cfg.phich_ng, num, den);
  // Ng * N_RB = num * N_RB / den
  const int nr = cfg.ofdm.n_rb;
  int groups = (num * nr + den * 8 - 1) / (den * 8);  // ceil(num*nr / (den*8))
  if (cfg.extended_cp) groups *= 2;
  return groups;
}

}  // namespace

SweepResult run_phich_sweep(const PhichConfig& cfg, bool verbose) {
  if (cfg.extended_cp)
    throw std::runtime_error("run_phich_sweep: extended cyclic prefix not yet supported by lte_phich (N_SF=2)");
  if (cfg.phich_duration != "normal" && cfg.phich_duration != "extended")
    throw std::runtime_error("run_phich_sweep: phich_duration must be normal|extended");

  const phy::lte::LteOfdmParams p = phy::lte::lte_ofdm_params(cfg.ofdm.n_rb, false);
  const int n_sc = p.occupied_sc();
  const int n_sym = p.n_sym();

  const int n_group = phich_n_groups(cfg);
  // Validate the configured (group_index, seq_index) against the resource pool.
  for (const auto& ch : cfg.channels) {
    if (ch.group_index < 0 || ch.group_index >= n_group)
      throw std::runtime_error("run_phich_sweep: group_index out of range (N_group=" + std::to_string(n_group) + ")");
    if (ch.seq_index < 0 || ch.seq_index > 7)
      throw std::runtime_error("run_phich_sweep: seq_index must be 0..7");
    if (ch.hi != 0 && ch.hi != 1)
      throw std::runtime_error("run_phich_sweep: hi must be 0 or 1");
  }

  const int n_pdcch_sym = cfg.phich_duration == "extended" ? 3 : 1;

  SweepResult res;
  res.sim_type = "phich";
  res.name = cfg.name;
  res.qam = "BPSK";
  res.mu = 0;
  res.n_fft = p.n_fft;
  res.n_rb = cfg.ofdm.n_rb;
  res.n_sym = n_sym;

  const int n_threads = resolve_threads(cfg.n_threads);

  std::vector<int> crsIdx;
  cvec crsSym;
  phy::lte::lte_crs_port0(p, cfg.n_cell_id, crsIdx, crsSym);

  // Group -> list of (channel index) summed onto that group's REs.
  std::vector<std::vector<int>> group_members(static_cast<std::size_t>(n_group));
  for (std::size_t ci = 0; ci < cfg.channels.size(); ++ci)
    group_members[static_cast<std::size_t>(cfg.channels[ci].group_index)].push_back(static_cast<int>(ci));

  // Per-group RE indices (12 each), computed once (deterministic in n_cell_id / m).
  std::vector<std::vector<int>> group_re(static_cast<std::size_t>(n_group));
  for (int m = 0; m < n_group; ++m)
    phy::lte::lte_phich_reg_indices(p, cfg.n_cell_id, n_pdcch_sym, cfg.phich_duration, n_group, m, group_re[static_cast<std::size_t>(m)]);

  const auto t0 = std::chrono::steady_clock::now();
  const int n_points = static_cast<int>(std::round((cfg.snr_stop_db - cfg.snr_start_db) / cfg.snr_step_db)) + 1;

  for (int ip = 0; ip < n_points; ++ip) {
    const float snr_db = cfg.snr_start_db + cfg.snr_step_db * static_cast<float>(ip);
    const float noise_var = ch::noise_var_from_snr_db(snr_db);
    const float time_noise = noise_var / static_cast<float>(p.n_fft);

    const bool fading = (cfg.channel != "awgn");

    std::uint64_t trials = 0, errs = 0;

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

        // ---- TX: build the subframe grid ----
        tx_grid.resize(n_sym, n_sc);
      // random HI per PHICH per trial (exercises both ACK and NACK detection)
      std::vector<int> hi(static_cast<std::size_t>(cfg.channels.size()));
      {
        bvec rbits;
        rng.random_bits(rbits, cfg.channels.size());
        for (std::size_t ci = 0; ci < cfg.channels.size(); ++ci)
          hi[ci] = rbits[ci] & 1;
      }

      for (int m = 0; m < n_group; ++m) {
        if (group_members[static_cast<std::size_t>(m)].empty()) continue;
        // sum the 12-symbol blocks of all PHICHs in this group (clause 6.9.3)
        std::vector<cf> acc(12, cf(0.f, 0.f));
        for (int ci : group_members[static_cast<std::size_t>(m)]) {
          cvec sym;
          phy::lte::lte_phich(m, cfg.channels[static_cast<std::size_t>(ci)].seq_index, hi[static_cast<std::size_t>(ci)],
                              cfg.n_cell_id, 0, sym);
          for (int i = 0; i < 12; ++i) acc[static_cast<std::size_t>(i)] += sym[static_cast<std::size_t>(i)];
        }
        const auto& re = group_re[static_cast<std::size_t>(m)];
        for (int i = 0; i < 12; ++i)
          tx_grid.at(re[static_cast<std::size_t>(i)] / n_sc, re[static_cast<std::size_t>(i)] % n_sc) = acc[static_cast<std::size_t>(i)];
      }
      for (std::size_t i = 0; i < crsIdx.size(); ++i)
        tx_grid.at(crsIdx[i] / n_sc, crsIdx[i] % n_sc) = crsSym[i];

      phy::lte::lte_ofdm_modulate(p, tx_grid, time_sig);
      if (fading) chan->process(time_sig);
      ch::add_awgn(time_sig, time_noise, rng);
      phy::lte::lte_ofdm_demodulate(p, time_sig, rx_grid);

      // ---- RX: CRS channel estimation per OFDM symbol ----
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
      for (int l = 0; l < n_sym; ++l)
        if (hSym[static_cast<std::size_t>(l)].empty()) hSym[static_cast<std::size_t>(l)] = hSym[0];

      // ---- RX: despread each PHICH and detect the HI bit ----
      // Scrambling sequence c(i), i = 0..11 (cell-specific, per subframe).
      const std::uint32_t cinit =
          ((static_cast<std::uint32_t>(0 / 2) + 1u) * (2u * static_cast<std::uint32_t>(cfg.n_cell_id) + 1u) * 512u +
           static_cast<std::uint32_t>(cfg.n_cell_id)) &
          ((1u << 31) - 1u);
      nr::GoldSequence g(cinit);
      std::uint8_t cbit[12];
      g.generate(cbit, 12);

      static const int kW[4][4] = {{1, 1, 1, 1}, {1, -1, 1, -1}, {1, 1, -1, -1}, {1, -1, -1, 1}};

      std::uint64_t local_err = 0;
      for (std::size_t ch_idx = 0; ch_idx < cfg.channels.size(); ++ch_idx) {
        const auto& ch = cfg.channels[ch_idx];
        const auto& re = group_re[static_cast<std::size_t>(ch.group_index)];
        // Equalise (1-tap MMSE) and despread: m = sum_i eq_i * conj(u) * w[i%4] * (1-2c[i]).
        // With u = (1+j)/sqrt(2), conj(u) * eq removes the BPSK rotation; the result's real
        // part carries the I-branch HI and the imaginary part the Q-branch HI.
        cf m(0.f, 0.f);
        for (int i = 0; i < 12; ++i) {
          const int l = re[static_cast<std::size_t>(i)] / n_sc, k = re[static_cast<std::size_t>(i)] % n_sc;
          const cf h = hSym[static_cast<std::size_t>(l)][static_cast<std::size_t>(k)];
          const float h2 = std::max(std::norm(h), 1e-6f);
          const cf eq = std::conj(h) * rx_grid.at(l, k) / h2;
          const int w = kW[ch.seq_index % 4][i % 4];
          const int descr = (1 - 2 * static_cast<int>(cbit[i])) * w;
          m += eq * cf(0.70710678f, -0.70710678f) * static_cast<float>(descr);
        }
        // The target HI lives on the I branch (seq 0..3) or Q branch (seq 4..7). With
        // m = 12*(1-2*hi) (+j for the Q branch), a negative decision means hi = 1.
        const float decision = (ch.seq_index >= 4) ? m.imag() : m.real();
        const int detected = (decision < 0.f) ? 1 : 0;
        if (detected != hi[ch_idx]) ++local_err;
      }
        slot_err[static_cast<std::size_t>(ci)] = local_err;
      });
      for (std::uint64_t ci = 0; ci < kSlotChunk; ++ci) errs += slot_err[static_cast<std::size_t>(ci)];
      trials += kSlotChunk;
    }

    SweepPoint sp;
    sp.snr_db = snr_db;
    sp.errors = errs;
    sp.bits = trials * cfg.channels.size();  // one HI bit per PHICH per subframe
    sp.ber_sim = sp.bits ? static_cast<double>(errs) / static_cast<double>(sp.bits) : 0.0;
    sp.ber_theory = 0.0;
    res.points.push_back(sp);
    if (verbose) {
      std::printf("  SNR %6.2f dB : HI-err=%.4e  (%llu/%llu)  (groups=%d, channels=%zu)\n", snr_db, sp.ber_sim,
                  static_cast<unsigned long long>(errs), static_cast<unsigned long long>(sp.bits), n_group,
                  cfg.channels.size());
      std::fflush(stdout);
    }
  }

  const auto t1 = std::chrono::steady_clock::now();
  res.elapsed_s = std::chrono::duration<double>(t1 - t0).count();
  res.throughput_mbps = 0.0;
  return res;
}

}  // namespace phy::sim
