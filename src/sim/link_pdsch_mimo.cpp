#include "phy/sim/link_pdsch_mimo.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <map>
#include <stdexcept>
#include <vector>

#include "phy/channel/awgn.h"
#include "phy/coding/crc.h"
#include "phy/coding/ldpc.h"
#include "phy/coding/segment.h"
#include "phy/common/mathx.h"
#include "phy/mimo/amc.h"
#include "phy/mimo/codebook.h"
#include "phy/mimo/csi.h"
#include "phy/mimo/dmrs_est.h"
#include "phy/mimo/interference.h"
#include "phy/mimo/layer_mapping.h"
#include "phy/mimo/matrix.h"
#include "phy/nr/modulation.h"
#include "phy/nr/sequence.h"
#include "phy/sim/parallel.h"

namespace phy::sim {

using mimo::CMatrix;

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

void ensure_ofdm(nr::OfdmParams& p) {
  if (p.n_fft <= 0) p.n_fft = static_cast<int>(math::next_pow2(static_cast<std::size_t>(p.occupied_sc())));
}

CMatrix sample_h(rnd::Rng& rng, int n_rx, int n_tx, bool awgn) {
  CMatrix H(n_rx, n_tx);
  const float scale = 1.f / std::sqrt(2.f);  // CN(0,1) from two N(0,1/2) components
  for (int r = 0; r < n_rx; ++r) {
    for (int p = 0; p < n_tx; ++p) {
      if (awgn) H.at(r, p) = (r == p) ? cf(1.f, 0.f) : cf(0.f, 0.f);
      else H.at(r, p) = scale * rng.cgauss();
    }
  }
  return H;
}

// Four-tap Rayleigh delay profile: frequency-selective but correlated across an RB,
// which is the regime in which a front-loaded DM-RS LS estimate is meaningful.
std::vector<CMatrix> sample_hk(rnd::Rng& rng, int n_rx, int n_tx, int n_sc, int n_fft, bool awgn) {
  std::vector<CMatrix> Hk(static_cast<std::size_t>(n_sc), CMatrix(n_rx, n_tx));
  if (awgn) {
    for (int k = 0; k < n_sc; ++k)
      for (int r = 0; r < n_rx; ++r)
        for (int p = 0; p < n_tx; ++p)
          Hk[static_cast<std::size_t>(k)].at(r, p) = (r == p) ? cf(1.f, 0.f) : cf(0.f, 0.f);
    return Hk;
  }
  constexpr int taps = 4;
  const float delays[taps] = {0.f, 1.f, 2.f, 3.f};
  const float powers[taps] = {0.55f, 0.25f, 0.13f, 0.07f};
  std::vector<std::vector<cf>> h_taps(static_cast<std::size_t>(n_rx * n_tx), std::vector<cf>(taps));
  for (int rp = 0; rp < n_rx * n_tx; ++rp)
    for (int t = 0; t < taps; ++t)
      h_taps[static_cast<std::size_t>(rp)][static_cast<std::size_t>(t)] =
          std::sqrt(powers[t] / 2.f) * rng.cgauss();
  for (int k = 0; k < n_sc; ++k) {
    for (int r = 0; r < n_rx; ++r) {
      for (int p = 0; p < n_tx; ++p) {
        cf hk(0.f, 0.f);
        for (int t = 0; t < taps; ++t) {
          const float angle = -2.f * kPi * static_cast<float>(k) * delays[t] / static_cast<float>(n_fft);
          hk += h_taps[static_cast<std::size_t>(r * n_tx + p)][static_cast<std::size_t>(t)] *
                cf(std::cos(angle), std::sin(angle));
        }
        Hk[static_cast<std::size_t>(k)].at(r, p) = hk;
      }
    }
  }
  return Hk;
}

// CSI feedback is computed from the same estimator the receiver uses. A flat channel
// realization is replicated over frequency so DM-RS noise and OCC separation affect PMI/CQI.
CMatrix csi_channel_from_estimate(rnd::Rng& rng, const CMatrix& H, const std::vector<cvec>& refs,
                                  int n_rx, int n_sc, int n_fft, float tx_gain, float noise_var) {
  if (refs.empty()) return mimo::scaled(H, tx_gain);
  std::vector<CMatrix> flat(static_cast<std::size_t>(n_sc), H);
  const std::vector<cvec> rx = mimo::observe_dmrs(flat, refs, n_rx, tx_gain, noise_var, rng);
  const std::vector<CMatrix> est =
      mimo::estimate_channel_from_dmrs(rx, refs, n_rx, tx_gain, n_sc, n_fft);
  return est[static_cast<std::size_t>(n_sc / 2)];
}

}  // namespace

SweepResult run_pdsch_mimo_sweep(const PdschMimoConfig& cfg, bool verbose) {
  PdschMimoConfig c = cfg;
  ensure_ofdm(c.ofdm);
  const int n_sc = c.ofdm.n_rb * 12;
  const int n_sym = c.ofdm.n_sym;
  const int n_tx = c.n_tx, n_rx = c.n_rx, layers = c.n_layers;
  const int l0 = c.dmrs_l0;

  if (n_tx <= 0 || n_rx <= 0 || layers <= 0 || layers > std::min(n_tx, n_rx))
    throw std::runtime_error("pdsch_mimo: require 0 < layers <= min(n_tx, n_rx)");
  if (l0 < 0 || l0 >= n_sym) throw std::runtime_error("pdsch_mimo: dmrs_l0 out of range");
  if (n_sc <= 0 || c.ofdm.occupied_sc() > c.ofdm.n_fft)
    throw std::runtime_error("pdsch_mimo: invalid OFDM parameters");

  const bool awgn_channel = (c.channel == "awgn");
  const int data_re = n_sc * (n_sym - 1);
  std::vector<int> data_k;
  data_k.reserve(static_cast<std::size_t>(data_re));
  for (int l = 0; l < n_sym; ++l) {
    if (l == l0) continue;
    for (int k = 0; k < n_sc; ++k) data_k.push_back(k);
  }

  SweepResult res;
  res.sim_type = "pdsch_mimo";
  res.name = c.name;
  res.mu = c.ofdm.mu;
  res.n_fft = c.ofdm.n_fft;
  res.n_rb = c.ofdm.n_rb;
  res.n_sym = n_sym;
  res.metrics["n_tx"] = n_tx;
  res.metrics["n_rx"] = n_rx;
  res.metrics["layers"] = layers;
  res.metrics["tx_power_db"] = c.tx_power_db;
  res.metrics["sir_db"] = c.sir_db;
  res.metrics["auto_amc"] = c.amc ? 1.0 : 0.0;

  const bool use_dmrs = (c.csi != "ideal");
  const mimo::MultiPortDmrsConfig dmrs_cfg{c.n_tx, c.n_id, 0, l0};
  const std::vector<cvec> csi_refs =
      use_dmrs ? mimo::pdsch_dmrs_multi_port(dmrs_cfg, 0, n_sc) : std::vector<cvec>{};
  res.metrics["dmrs_csi"] = use_dmrs ? 1.0 : 0.0;

  const int n_threads = resolve_threads(c.n_threads);
  const auto t0 = std::chrono::steady_clock::now();
  std::uint64_t total_bits_all = 0;
  const int n_points = static_cast<int>(
      std::round((c.snr_stop_db - c.snr_start_db) / c.snr_step_db)) + 1;
  const float tx_gain = std::pow(10.f, c.tx_power_db / 20.f);
  const float inv_sqrt_layers = 1.f / std::sqrt(static_cast<float>(layers));

  for (int ip = 0; ip < n_points; ++ip) {
    const float snr_db = c.snr_start_db + c.snr_step_db * static_cast<float>(ip);
    const float noise_var = ch::noise_var_from_snr_db(snr_db);
    rnd::Rng sel_rng(slot_seed(c.seed, static_cast<std::uint64_t>(ip), 0));

    // --- CSI/AMC decision for this SNR point (fixed within the sweep point) ---
    int cqi = 0;
    if (c.amc) {
      // Ergodic capacity is an upper bound for a finite-code block-fading link. Apply a
      // conservative gap so the selected MCS tracks observed BLER instead of Shannon BLER=0.
      constexpr int kCsiSamples = 24;
      // DM-RS estimates carry pilot noise and frequency-interpolation error; use a
      // larger backoff than the ideal-CSI reference so the selected MCS stays decodable.
      const double kAmcCapacityGap = use_dmrs ? 0.12 : 0.22;
      double se_sum = 0.0;
      for (int s = 0; s < kCsiSamples; ++s) {
        const CMatrix H = sample_h(sel_rng, n_rx, n_tx, awgn_channel);
        const CMatrix Hcsi = csi_channel_from_estimate(sel_rng, H, csi_refs, n_rx, n_sc, c.ofdm.n_fft, tx_gain, noise_var);
        const mimo::CsiReport cs = mimo::select_csi(Hcsi, layers, noise_var, n_tx);
        se_sum += static_cast<double>(cs.capacity_bps_hz) / layers;
      }
      const double se = kAmcCapacityGap * se_sum / kCsiSamples;
      cqi = mimo::cqi_from_spectral_efficiency(se);
    }
    const mimo::Mcs mcs = c.amc ? mimo::mcs_from_cqi(cqi) : mimo::Mcs{0, c.qam, c.code_rate};
    const int Qm = nr::qam_bits(mcs.qam);
    const double rate = mcs.code_rate;

    int pmi = c.pmi;
    if (pmi < 0) {
      const CMatrix H = sample_h(sel_rng, n_rx, n_tx, awgn_channel);
      const CMatrix Hcsi = csi_channel_from_estimate(sel_rng, H, csi_refs, n_rx, n_sc, c.ofdm.n_fft, tx_gain, noise_var);
      const mimo::CsiReport cs = mimo::select_csi(Hcsi, layers, noise_var, n_tx);
      pmi = cs.pmi % mimo::codebook_size(n_tx, layers);
    }
    const CMatrix W = mimo::codebook_matrix(n_tx, layers, pmi);

    const int G = data_re * layers * Qm;
    const int A = std::max(1, static_cast<int>(std::floor(G * rate)) - 24);
    const int B = A + 24;
    const int bgn = select_bgn(A, rate);
    const coding::LdpcSegInfo seg = coding::ldpc_segmentation_info(B, bgn);
    std::vector<int> E_c(static_cast<std::size_t>(seg.C));
    for (int cb = 0; cb < seg.C; ++cb) E_c[static_cast<std::size_t>(cb)] = per_cb_E(cb, seg.C, G, Qm);
    const int Nfull = coding::ldpc_params(bgn, seg.K).N;

    std::uint64_t slots = 0, block_errors = 0;
    double mse_sum = 0.0;
    while (slots < static_cast<std::uint64_t>(c.min_slots)) {
      std::vector<std::uint64_t> slot_err(static_cast<std::size_t>(kSlotChunk), 0);
      std::vector<float> slot_mse(static_cast<std::size_t>(kSlotChunk), 0.f);
      parallel_for(n_threads, kSlotChunk, [&](std::uint64_t ci) {
        const std::uint64_t slot = slots + ci;
        rnd::Rng rng(slot_seed(c.seed, static_cast<std::uint64_t>(ip), slot));

        // Correlated frequency-selective block fading: one MIMO matrix per subcarrier,
        // constant across OFDM symbols of the slot. AWGN uses identity H.
        const std::vector<CMatrix> Hk =
            sample_hk(rng, n_rx, n_tx, n_sc, c.ofdm.n_fft, awgn_channel);

        // ---- TB encoding (one codeword spanning all layers) ----
        bvec tb, tb_crc;
        rng.random_bits(tb, static_cast<std::size_t>(A));
        tb_crc = tb;
        coding::crc_append(tb_crc, coding::CrcType::CRC24A);
        std::vector<bvec> cbs, cws;
        coding::ldpc_segment(tb_crc.data(), B, bgn, cbs);
        cws.resize(static_cast<std::size_t>(seg.C));
        for (int cb = 0; cb < seg.C; ++cb)
          coding::ldpc_encode(cbs[static_cast<std::size_t>(cb)].data(), seg.K, bgn, cws[static_cast<std::size_t>(cb)]);

        bvec coded;
        coded.reserve(static_cast<std::size_t>(G));
        for (int cb = 0; cb < seg.C; ++cb) {
          bvec rm;
          coding::ldpc_rate_match(cws[static_cast<std::size_t>(cb)].data(), seg.K, seg.F, bgn,
                                  E_c[static_cast<std::size_t>(cb)], 0, Qm, rm);
          coded.insert(coded.end(), rm.begin(), rm.end());
        }
        bvec scr = coded;
        nr::nr_scramble(scr, nr::c_init_rnti(c.rnti, 0, static_cast<std::uint32_t>(slot & 0x3FFFu)));

        // ---- layer mapping + precoding ----
        std::vector<cvec> tx_ports(static_cast<std::size_t>(n_tx), cvec(static_cast<std::size_t>(data_re)));
        std::size_t s = 0;
        for (int re = 0; re < data_re; ++re) {
          cvec ls(static_cast<std::size_t>(layers));
          for (int l = 0; l < layers; ++l) {
            bvec chunk(static_cast<std::size_t>(Qm));
            for (int b = 0; b < Qm; ++b)
              chunk[static_cast<std::size_t>(b)] = scr[s * static_cast<std::size_t>(Qm) + static_cast<std::size_t>(b)];
            cf sym;
            nr::qam_modulate(chunk, 1, mcs.qam, &sym, c.bit_order);
            ls[static_cast<std::size_t>(l)] = sym;
            ++s;
          }
          const cvec xp = mimo::precode_symbol(ls, W);
          for (int p = 0; p < n_tx; ++p) tx_ports[static_cast<std::size_t>(p)][static_cast<std::size_t>(re)] = xp[static_cast<std::size_t>(p)] * tx_gain;
        }

        // ---- MIMO channel + noise + interference ----
        std::vector<cvec> rx_ports(static_cast<std::size_t>(n_rx), cvec(static_cast<std::size_t>(data_re)));
        const float sigma = std::sqrt(noise_var / 2.f);
        for (int re = 0; re < data_re; ++re) {
          const CMatrix& H = Hk[static_cast<std::size_t>(data_k[static_cast<std::size_t>(re)])];
          for (int r = 0; r < n_rx; ++r) {
            cf y(0.f, 0.f);
            for (int p = 0; p < n_tx; ++p) y += H.at(r, p) * tx_ports[static_cast<std::size_t>(p)][static_cast<std::size_t>(re)];
            y += cf(sigma * rng.gauss(), sigma * rng.gauss());
            rx_ports[static_cast<std::size_t>(r)][static_cast<std::size_t>(re)] = y;
          }
        }
        mimo::add_mimo_interference(rx_ports, tx_gain * tx_gain, c.sir_db, rng);

        // ---- CSI acquisition: DM-RS LS estimate (non-ideal) or true channel (reference) ----
        std::vector<CMatrix> Heq;
        Heq.reserve(static_cast<std::size_t>(n_sc));
        if (use_dmrs) {
          const std::vector<cvec> refs =
              mimo::pdsch_dmrs_multi_port(dmrs_cfg, static_cast<int>(slot & 0x3FFFu), n_sc);
          const std::vector<cvec> pilots = mimo::observe_dmrs(Hk, refs, n_rx, tx_gain, noise_var, rng);
          Heq = mimo::estimate_channel_from_dmrs(pilots, refs, n_rx, tx_gain, n_sc, c.ofdm.n_fft);
        } else {
          for (const CMatrix& h : Hk) Heq.push_back(mimo::scaled(h, tx_gain));
        }
        slot_mse[static_cast<std::size_t>(ci)] = mimo::dmrs_estimation_mse(Heq, Hk, tx_gain);

        // ---- ZF/MMSE-style receive filtering with per-layer effective noise ----
        std::vector<float> llr(static_cast<std::size_t>(G), 0.f);
        std::size_t bitpos = 0;
        for (int re = 0; re < data_re; ++re) {
          const CMatrix& H = Heq[static_cast<std::size_t>(data_k[static_cast<std::size_t>(re)])];
          CMatrix Heff = mimo::multiply(H, W);
          for (auto& v : Heff.data) v *= inv_sqrt_layers;
          CMatrix gram(layers, layers);
          for (int a = 0; a < layers; ++a) {
            for (int b = 0; b < layers; ++b) {
              cf sum(0.f, 0.f);
              for (int r = 0; r < n_rx; ++r) sum += std::conj(Heff.at(r, a)) * Heff.at(r, b);
              gram.at(a, b) = sum;
            }
          }
          CMatrix invG;
          if (!mimo::inverse(mimo::add_scaled_identity(gram, 1e-6f), invG))
            invG = mimo::scaled(mimo::identity(layers), 1e6f);
          const CMatrix Hh = mimo::conj_transpose(Heff);
          cvec y(static_cast<std::size_t>(n_rx));
          for (int r = 0; r < n_rx; ++r) y[static_cast<std::size_t>(r)] = rx_ports[static_cast<std::size_t>(r)][static_cast<std::size_t>(re)];
          const cvec matched = mimo::mat_vec(Hh, y);
          const cvec xhat = mimo::mat_vec(invG, matched);
          for (int l = 0; l < layers; ++l) {
            const float nv = std::max(1e-6f, noise_var * static_cast<float>(invG.at(l, l).real()));
            nr::qam_llr(&xhat[static_cast<std::size_t>(l)], 1, mcs.qam, nv, &llr[bitpos], c.bit_order);
            bitpos += static_cast<std::size_t>(Qm);
          }
        }

        // ---- de-scramble, rate recover, LDPC decode, CRC ----
        {
          nr::GoldSequence g(nr::c_init_rnti(c.rnti, 0, static_cast<std::uint32_t>(slot & 0x3FFFu)));
          for (std::size_t i = 0; i < llr.size(); ++i)
            if (g.next()) llr[i] = -llr[i];
        }
        std::vector<fvec> accum(static_cast<std::size_t>(seg.C), fvec(static_cast<std::size_t>(Nfull), 0.f));
        std::size_t offset = 0;
        for (int cb = 0; cb < seg.C; ++cb) {
          fvec full;
          coding::ldpc_rate_recover(&llr[offset], seg.K, seg.F, bgn, E_c[static_cast<std::size_t>(cb)], 0, Qm, full);
          offset += static_cast<std::size_t>(E_c[static_cast<std::size_t>(cb)]);
          for (std::size_t i = 0; i < full.size(); ++i) accum[static_cast<std::size_t>(cb)][i] += full[i];
        }
        std::vector<bvec> dec_cbs;
        for (int cb = 0; cb < seg.C; ++cb) {
          bvec dec;
          coding::ldpc_decode_bits(accum[static_cast<std::size_t>(cb)].data(), seg.K, bgn, c.ldpc_iter, 0.75f, dec);
          dec_cbs.push_back(std::move(dec));
        }
        bvec rec;
        coding::ldpc_desegment(dec_cbs, B, bgn, rec);
        slot_err[static_cast<std::size_t>(ci)] = coding::crc_check(rec, coding::CrcType::CRC24A) ? 0u : 1u;
      });
      for (std::uint64_t ci = 0; ci < kSlotChunk; ++ci) {
        block_errors += slot_err[static_cast<std::size_t>(ci)];
        mse_sum += slot_mse[static_cast<std::size_t>(ci)];
      }
      slots += kSlotChunk;
    }

    SweepPoint p;
    p.snr_db = snr_db;
    p.errors = block_errors;
    p.bits = slots;
    p.ber_sim = slots ? static_cast<double>(block_errors) / static_cast<double>(slots) : 0.0;
    p.ber_theory = 0.0;
    res.points.push_back(p);
    total_bits_all += slots * static_cast<std::uint64_t>(A);

    // Per-point AMC/CSI state (constant over the point by design).
    res.metrics["pmi"] = pmi;
    res.metrics["cqi"] = cqi;
    res.metrics["mcs_qam_bits"] = Qm;
    res.metrics["code_rate"] = rate;
    res.metrics["spectral_efficiency"] = mimo::spectral_efficiency(mcs);
    res.metrics["A"] = A;
    res.metrics["dmrs_mse"] = slots ? mse_sum / static_cast<double>(slots) : 0.0;

    if (verbose) {
      std::printf("  SNR %6.2f dB : BLER=%.4e  err=%llu/%llu  rank=%d pmi=%d cqi=%d %s R=%.2f\n", snr_db,
                  p.ber_sim, static_cast<unsigned long long>(block_errors), static_cast<unsigned long long>(slots),
                  layers, pmi, cqi, nr::qam_to_string(mcs.qam), rate);
      std::fflush(stdout);
    }
  }

  const auto t1 = std::chrono::steady_clock::now();
  res.elapsed_s = std::chrono::duration<double>(t1 - t0).count();
  res.throughput_mbps = res.elapsed_s > 0.0 ? static_cast<double>(total_bits_all) / res.elapsed_s / 1e6 : 0.0;
  return res;
}

}  // namespace phy::sim
