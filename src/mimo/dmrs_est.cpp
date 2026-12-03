#include "phy/mimo/dmrs_est.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "phy/nr/dmrs.h"

namespace phy::mimo {

namespace {

void validate(const MultiPortDmrsConfig& cfg, int n_sc) {
  if (cfg.n_tx != 1 && cfg.n_tx != 2 && cfg.n_tx != 4 && cfg.n_tx != 8)
    throw std::runtime_error("dmrs_est: only 1/2/4/8 DM-RS ports are supported");
  if (n_sc <= 0 || n_sc % 12 != 0)
    throw std::runtime_error("dmrs_est: n_sc must be a positive multiple of 12");
}

// TS 38.211 Table 7.4.1.3-1 (single-symbol, configuration type 1) group assignment:
// 4 ports: {1000,1001} / {1002,1003}; 8 ports: {1000,1001,1004,1005} / {1002,1003,1006,1007}.
int cdm_group(int port, int n_tx) {
  if (n_tx <= 2) return 0;
  if (n_tx <= 4) return port < 2 ? 0 : 1;
  return (port % 4) < 2 ? 0 : 1;
}

int index_in_group(int port, int n_tx) {
  if (n_tx <= 4) return port % 2;
  if (port < 2) return port;        // group 0: ports 0,1 -> 0,1
  if (port < 4) return port - 2;    // group 1: ports 2,3 -> 0,1
  if (port < 6) return port - 2;    // group 0: ports 4,5 -> 2,3
  return port - 4;                  // group 1: ports 6,7 -> 2,3
}

int ports_in_group(int group, int n_tx) {
  if (n_tx <= 2) return n_tx;
  if (n_tx == 4) return 2;
  return group == 0 ? 4 : 4;
}

// Orthogonal cover codes over the six DM-RS REs of one CDM group per RB.
// DFT rows of length six keep A^H A diagonal for 1/2/4 ports in a group.
cf occ_value(int idx, int count, int j) {
  int q = 0;
  if (count == 2) q = (idx == 0) ? 0 : 3;
  else if (count == 4) q = idx & 3;
  const float angle = 2.f * kPi * static_cast<float>(q * j) / 6.f;
  return cf(std::cos(angle), std::sin(angle));
}

}  // namespace

std::vector<cvec> pdsch_dmrs_multi_port(const MultiPortDmrsConfig& cfg, int slot, int n_sc) {
  validate(cfg, n_sc);
  std::vector<cvec> refs(static_cast<std::size_t>(cfg.n_tx), cvec(static_cast<std::size_t>(n_sc), cf(0.f, 0.f)));

  for (int g = 0; g < 2; ++g) {
    nr::DmrsConfig dcfg{cfg.n_id, cfg.n_scid ^ g, cfg.l0};
    cvec base;
    nr::pdsch_dmrs_type1(dcfg, slot, n_sc, base);
    if (static_cast<int>(base.size()) != n_sc / 2)
      throw std::runtime_error("dmrs_est: unexpected base sequence length");

    for (int p = 0; p < cfg.n_tx; ++p) {
      if (cdm_group(p, cfg.n_tx) != g) continue;
      const int idx = index_in_group(p, cfg.n_tx);
      const int count = ports_in_group(g, cfg.n_tx);
      for (int rb = 0; rb < n_sc / 12; ++rb) {
        for (int j = 0; j < 6; ++j) {
          const int k = 12 * rb + 2 * j + g;
          refs[static_cast<std::size_t>(p)][static_cast<std::size_t>(k)] =
              base[static_cast<std::size_t>(rb * 6 + j)] * occ_value(idx, count, j);
        }
      }
    }
  }
  return refs;
}

std::vector<cvec> observe_dmrs(const std::vector<CMatrix>& Hk, const std::vector<cvec>& refs,
                               int n_rx, float tx_gain, float noise_var, rnd::Rng& rng) {
  const int n_sc = static_cast<int>(Hk.size());
  if (n_sc <= 0 || refs.empty() || tx_gain <= 0.f || noise_var < 0.f)
    throw std::runtime_error("dmrs_est: invalid observation arguments");
  const int n_tx = static_cast<int>(refs.size());
  std::vector<cvec> rx(static_cast<std::size_t>(n_rx), cvec(static_cast<std::size_t>(n_sc), cf(0.f, 0.f)));
  const float sigma = std::sqrt(noise_var / 2.f);
  for (int k = 0; k < n_sc; ++k) {
    for (int r = 0; r < n_rx; ++r) {
      cf y(0.f, 0.f);
      for (int p = 0; p < n_tx; ++p)
        y += Hk[static_cast<std::size_t>(k)].at(r, p) * refs[static_cast<std::size_t>(p)][static_cast<std::size_t>(k)];
      y *= tx_gain;
      y += cf(sigma * rng.gauss(), sigma * rng.gauss());
      rx[static_cast<std::size_t>(r)][static_cast<std::size_t>(k)] = y;
    }
  }
  return rx;
}

std::vector<CMatrix> estimate_channel_from_dmrs(const std::vector<cvec>& rx_pilots,
                                                const std::vector<cvec>& refs, int n_rx,
                                                float tx_gain, int n_sc, int n_fft) {
  if (rx_pilots.size() != static_cast<std::size_t>(n_rx) || refs.empty() || tx_gain <= 0.f ||
      n_sc % 12 != 0 || n_fft <= 0)
    throw std::runtime_error("dmrs_est: invalid estimator arguments");
  const int n_tx = static_cast<int>(refs.size());
  const int n_rb = n_sc / 12;
  constexpr int kTaps = 4;
  const auto basis = [n_fft](int k, int t) {
    static constexpr float delays[kTaps] = {0.f, 1.f, 2.f, 3.f};
    const float angle = -2.f * kPi * static_cast<float>(k) * delays[t] / static_cast<float>(n_fft);
    return cf(std::cos(angle), std::sin(angle));
  };

  // Parametric LS: fit delay-tap coefficients from all pilot REs of a CDM group, then
  // reconstruct H(k) on every subcarrier. This removes the RB-internal flatness error
  // while pilot noise still propagates into the estimate.
  std::vector<std::vector<cf>> coef(static_cast<std::size_t>(n_rx),
                                    std::vector<cf>(static_cast<std::size_t>(n_tx * kTaps), cf(0.f, 0.f)));
  for (int g = 0; g < 2; ++g) {
    std::vector<int> ports;
    for (int p = 0; p < n_tx; ++p)
      if (cdm_group(p, n_tx) == g) ports.push_back(p);
    if (ports.empty()) continue;
    const int count = static_cast<int>(ports.size());
    const int rows = 6 * n_rb;
    const int unknowns = count * kTaps;

    CMatrix A(rows, unknowns);
    for (int rb = 0; rb < n_rb; ++rb) {
      for (int j = 0; j < 6; ++j) {
        const int k = 12 * rb + 2 * j + g;
        const int row = rb * 6 + j;
        for (int q = 0; q < count; ++q)
          for (int t = 0; t < kTaps; ++t)
            A.at(row, q * kTaps + t) =
                refs[static_cast<std::size_t>(ports[static_cast<std::size_t>(q)])][static_cast<std::size_t>(k)] *
                basis(k, t);
      }
    }
    const CMatrix ah = conj_transpose(A);
    CMatrix inv;
    if (!inverse(add_scaled_identity(multiply(ah, A), 1e-4f), inv))
      inv = scaled(identity(unknowns), 1e6f);

    for (int rx = 0; rx < n_rx; ++rx) {
      cvec y(static_cast<std::size_t>(rows));
      for (int rb = 0; rb < n_rb; ++rb)
        for (int j = 0; j < 6; ++j)
          y[static_cast<std::size_t>(rb * 6 + j)] =
              rx_pilots[static_cast<std::size_t>(rx)][static_cast<std::size_t>(12 * rb + 2 * j + g)];
      const cvec h = mat_vec(inv, mat_vec(ah, y));
      for (int q = 0; q < count; ++q)
        for (int t = 0; t < kTaps; ++t)
          coef[static_cast<std::size_t>(rx)][static_cast<std::size_t>(ports[static_cast<std::size_t>(q)] * kTaps + t)] =
              h[static_cast<std::size_t>(q * kTaps + t)];
    }
  }

  std::vector<CMatrix> out(static_cast<std::size_t>(n_sc), CMatrix(n_rx, n_tx));
  for (int k = 0; k < n_sc; ++k) {
    std::vector<cf> b(kTaps);
    for (int t = 0; t < kTaps; ++t) b[static_cast<std::size_t>(t)] = basis(k, t);
    for (int rx = 0; rx < n_rx; ++rx) {
      for (int p = 0; p < n_tx; ++p) {
        cf hk(0.f, 0.f);
        for (int t = 0; t < kTaps; ++t)
          hk += coef[static_cast<std::size_t>(rx)][static_cast<std::size_t>(p * kTaps + t)] * b[static_cast<std::size_t>(t)];
        out[static_cast<std::size_t>(k)].at(rx, p) = hk / tx_gain;
      }
    }
  }
  return out;
}

float dmrs_estimation_mse(const std::vector<CMatrix>& estimated,
                          const std::vector<CMatrix>& true_h, float tx_gain) {
  if (estimated.size() != true_h.size() || estimated.empty()) return 0.f;
  double sum = 0.0;
  int count = 0;
  for (std::size_t k = 0; k < estimated.size(); ++k) {
    const CMatrix& a = estimated[k];
    const CMatrix& b = true_h[k];
    if (a.rows != b.rows || a.cols != b.cols) continue;
    for (int r = 0; r < a.rows; ++r)
      for (int p = 0; p < a.cols; ++p) {
        sum += std::norm(a.at(r, p) - b.at(r, p) * tx_gain);
        ++count;
      }
  }
  return count > 0 ? static_cast<float>(sum / count) : 0.f;
}

}  // namespace phy::mimo
