// phy/channel/delay_line.h
// Tapped-delay-line (TDL) channel models for link-level simulation.
//   - Built-in LTE EPA/EVA/ETU profiles (TS 36.101 Annex B).
//   - Built-in NR TDL-A profile (TR 38.901 Table 7.7.2-1, delay spread scaled).
//   - Arbitrary custom tap table (delays in ns, powers in dB).
// Time-domain FIR implementation with per-tap Doppler modeled by sum-of-sinusoids
// (Jakes spectrum), so it integrates directly with the existing CP-OFDM time-domain chain.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "phy/common/random.h"
#include "phy/common/types.h"

namespace phy::ch {

struct DelayLineProfile {
  std::string name{"awgn"};
  double doppler_hz{5.0};
  std::vector<double> delays_ns;    // tap delays (ascending)
  std::vector<double> powers_db;    // tap powers, relative (normalized to unit total power at use)
};

// Built-in profiles. doppler_hz defaults: EPA/EVA/TDL -> 5 Hz, ETU -> 70 Hz (3GPP classic).
DelayLineProfile profile_awgn(double doppler_hz = 5.0);
DelayLineProfile profile_epa(double doppler_hz = 5.0);
DelayLineProfile profile_eva(double doppler_hz = 5.0);
DelayLineProfile profile_etu(double doppler_hz = 70.0);
DelayLineProfile profile_tdl_a(double delay_spread_ns = 100.0, double doppler_hz = 5.0);

DelayLineProfile profile_from_name(const std::string& name, double doppler_hz, double delay_spread_ns);

// Sample-accurate time-domain channel filter with linear-interpolated fractional delays.
class DelayLineChannel {
 public:
  // profile: tap table; sample_rate: Hz; rng: seeds the Doppler phases.
  DelayLineChannel(const DelayLineProfile& profile, double sample_rate, rnd::Rng& rng);

  std::size_t num_taps() const { return taps_.size(); }
  // Processes x[0..n) into out[0..n). In-place (x == out) is allowed.
  void process(const cf* x, std::size_t n, cf* out);
  void process(cvec& x);

 private:
  struct Tap {
    double delay_samples{0.0};
    float amp{0.f};
    int sinusoids{16};
    std::vector<cf> rot;    // per-sinusoid rotation exp(j*w/fs)
    std::vector<cf> state;  // per-sinusoid current phasor
  };

  std::vector<Tap> taps_;
  std::vector<cf> buf_;
  std::size_t cap_{0};
  std::size_t head_{0};
};

}  // namespace phy::ch
