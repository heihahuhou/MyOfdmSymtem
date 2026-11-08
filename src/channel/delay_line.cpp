// phy/channel/delay_line.cpp
#include "phy/channel/delay_line.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace phy::ch {

namespace {

DelayLineProfile make_profile(const char* name, double doppler, std::initializer_list<double> delays_ns,
                              std::initializer_list<double> powers_db) {
  DelayLineProfile p;
  p.name = name;
  p.doppler_hz = doppler;
  p.delays_ns.assign(delays_ns);
  p.powers_db.assign(powers_db);
  return p;
}

// Doppler sum-of-sinusoids (Jakes-like spectrum): each tap is
//   g(t) = (1/sqrt(M)) * sum_{m} exp(j*(2*pi*f_d*cos(theta_m)*t + phi_m))
// Angles theta_m are drawn uniformly at random. NOTE: the deterministic variant
// theta_m = 2*pi*(m - 0.5)/M is a classic trap -- it produces DUPLICATE Doppler
// frequencies for m and M-1-m (cos(-x) == cos(x)), so the cross terms do not average
// out and the tap gain loses ~14% of its average power. Randomized angles avoid this.
struct DopplerOscillator {
  std::size_t m = 0;
  std::vector<cf> rot;
  std::vector<cf> state;

  void init(double f_d, double fs, std::size_t M, rnd::Rng& rng) {
    m = M;
    rot.resize(m);
    state.resize(m);
    const double inv_sqrt_m = 1.0 / std::sqrt(static_cast<double>(m));
    for (std::size_t i = 0; i < m; ++i) {
      const double theta = 2.0 * kPiD * static_cast<double>(rng.uniform());
      const double w = 2.0 * kPiD * f_d * std::cos(theta);
      const double w_step = w / fs;
      rot[i] = cf(static_cast<float>(std::cos(w_step)), static_cast<float>(std::sin(w_step)));
      const double phi = 2.0 * kPiD * static_cast<double>(rng.uniform());
      state[i] = cf(static_cast<float>(std::cos(phi) * inv_sqrt_m), static_cast<float>(std::sin(phi) * inv_sqrt_m));
    }
  }

  cf next() {
    cf sum(0.f, 0.f);
    for (std::size_t i = 0; i < m; ++i) {
      sum += state[i];
      state[i] *= rot[i];
    }
    return sum;
  }
};;

}  // namespace

DelayLineProfile profile_awgn(double doppler_hz) {
  DelayLineProfile p;
  p.name = "awgn";
  p.doppler_hz = doppler_hz;
  p.delays_ns = {0.0};
  p.powers_db = {0.0};
  return p;
}

DelayLineProfile profile_epa(double doppler_hz) {
  // TS 36.101 Table B.2.1-1 "Extended Pedestrian A model (EPA)"
  return make_profile("epa", doppler_hz, {0, 30, 70, 90, 110, 190, 410},
                      {0.0, -1.0, -2.0, -3.0, -8.0, -17.2, -20.8});
}

DelayLineProfile profile_eva(double doppler_hz) {
  // TS 36.101 Table B.2.1-2 "Extended Vehicular A model (EVA)"
  return make_profile("eva", doppler_hz, {0, 30, 150, 310, 370, 710, 1090, 1730, 2510},
                      {0.0, -1.5, -1.4, -3.6, -0.6, -9.1, -7.0, -12.0, -16.9});
}

DelayLineProfile profile_etu(double doppler_hz) {
  // TS 36.101 Table B.2.1-3 "Extended Typical Urban model (ETU)"
  return make_profile("etu", doppler_hz, {0, 50, 120, 200, 230, 500, 1600, 2300, 5000},
                      {-1.0, -1.0, -1.0, 0.0, 0.0, 0.0, -3.0, -5.0, -7.0});
}

DelayLineProfile profile_tdl_a(double delay_spread_ns, double doppler_hz) {
  // TR 38.901 Table 7.7.2-1 "TDL-A". Delays below are normalized to the delay spread,
  // scaled here by delay_spread_ns. Values carried from common references; MUST be
  // re-verified against the normative table during the M1 consistency step.
  DelayLineProfile p;
  p.name = "tdl_a";
  p.doppler_hz = doppler_hz;
  const double delays_norm[] = {0,       0.3819, 0.4025, 0.5868, 0.4610, 0.5375, 0.6708, 0.5750,
                                0.7618, 1.5375, 1.8978, 2.2242, 2.1718, 2.4942, 2.5119, 3.0582,
                                4.0810, 4.4579, 4.5695, 4.7966, 5.0066, 5.3043, 9.6586};
  const double powers_db[] = {0,     -13.4, -13.6, -19.8, -14.4, -18.3, -22.1, -17.6, -19.0,
                              -21.4, -22.5, -20.2, -21.4, -22.2, -24.3, -24.2, -25.0, -27.3,
                              -26.0, -27.4, -28.5, -29.6, -33.6};
  p.delays_ns.assign(std::begin(delays_norm), std::end(delays_norm));
  for (auto& d : p.delays_ns) d *= delay_spread_ns;
  p.powers_db.assign(std::begin(powers_db), std::end(powers_db));
  return p;
}

DelayLineProfile profile_from_name(const std::string& name, double doppler_hz, double delay_spread_ns) {
  if (name == "awgn") return profile_awgn(doppler_hz);
  if (name == "epa") return profile_epa(doppler_hz);
  if (name == "eva") return profile_eva(doppler_hz);
  if (name == "etu") return profile_etu(doppler_hz);
  if (name == "tdl_a" || name == "tdla") return profile_tdl_a(delay_spread_ns, doppler_hz);
  throw std::runtime_error("unknown channel profile: " + name);
}

DelayLineChannel::DelayLineChannel(const DelayLineProfile& profile, double sample_rate, rnd::Rng& rng) {
  if (profile.delays_ns.size() != profile.powers_db.size() || profile.delays_ns.empty())
    throw std::runtime_error("DelayLineChannel: delay/power table size mismatch");

  // Normalize total power to 1 so the channel preserves average RE energy.
  double sum_lin = 0.0;
  std::vector<double> lin(profile.powers_db.size());
  for (std::size_t k = 0; k < lin.size(); ++k) {
    lin[k] = std::pow(10.0, profile.powers_db[k] / 10.0);
    sum_lin += lin[k];
  }

  double max_delay_samples = 0.0;
  taps_.resize(profile.delays_ns.size());
  for (std::size_t k = 0; k < taps_.size(); ++k) {
    Tap& t = taps_[k];
    t.delay_samples = profile.delays_ns[k] * 1e-9 * sample_rate;
    t.amp = static_cast<float>(std::sqrt(lin[k] / sum_lin));
    max_delay_samples = std::max(max_delay_samples, t.delay_samples);
    DopplerOscillator osc;
    osc.init(profile.doppler_hz, sample_rate, static_cast<std::size_t>(t.sinusoids), rng);
    t.rot = std::move(osc.rot);
    t.state = std::move(osc.state);
  }

  cap_ = static_cast<std::size_t>(std::ceil(max_delay_samples)) + 2;
  if (cap_ < 2) cap_ = 2;
  buf_.assign(cap_, cf(0.f, 0.f));
  head_ = cap_ - 1;
}

void DelayLineChannel::process(const cf* x, std::size_t n, cf* out) {
  for (std::size_t i = 0; i < n; ++i) {
    head_ = (head_ + 1) % cap_;
    buf_[head_] = x[i];

    cf y(0.f, 0.f);
    for (Tap& t : taps_) {
      const double d = t.delay_samples;
      const long i0 = static_cast<long>(std::floor(d));
      const float frac = static_cast<float>(d - static_cast<double>(i0));

      const std::size_t p1 = (head_ + cap_ - static_cast<std::size_t>(i0)) % cap_;
      const std::size_t p0 = (p1 + cap_ - 1) % cap_;

      const cf xd = buf_[p1] * (1.f - frac) + buf_[p0] * frac;

      cf g(0.f, 0.f);
      for (std::size_t m = 0; m < t.rot.size(); ++m) {
        g += t.state[m];
        t.state[m] *= t.rot[m];
      }
      y += g * t.amp * xd;
    }
    out[i] = y;
  }
}

void DelayLineChannel::process(cvec& x) {
  cvec out(x.size());
  process(x.data(), x.size(), out.data());
  x.swap(out);
}

}  // namespace phy::ch
