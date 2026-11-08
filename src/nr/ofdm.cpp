// phy/nr/ofdm.cpp
#include "phy/nr/ofdm.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <memory>
#include <stdexcept>

namespace phy::nr {

Numerology Numerology::from_scs_khz(int scs_khz) {
  Numerology n;
  switch (scs_khz) {
    case 15: n.mu = 0; break;
    case 30: n.mu = 1; break;
    case 60: n.mu = 2; break;
    case 120: n.mu = 3; break;
    case 240: n.mu = 4; break;
    default: throw std::runtime_error("unsupported subcarrier spacing (kHz): " + std::to_string(scs_khz));
  }
  return n;
}

int cp_samples(int n_fft, int mu, int l) {
  const long N = static_cast<long>(n_fft);
  const long normal = (144L * N) / 2048L;
  const long extra = (16L * static_cast<long>(1 << mu) * N) / 2048L;
  const bool first = (l == 0) || (l == 7 * (1 << mu));
  return static_cast<int>(normal + (first ? extra : 0));
}

int OfdmParams::slot_samples() const {
  int total = 0;
  for (int l = 0; l < n_sym; ++l) total += cp_len(l) + n_fft;
  return total;
}

namespace {

// Reuse one FFT plan to avoid rebuilding twiddle factors per symbol
thread_local std::vector<std::unique_ptr<dsp::Fft>> g_plans;

class ScopedPlan {
 public:
  explicit ScopedPlan(int n) : n_(static_cast<std::size_t>(n)) {
    // simple impl: build on demand, cache up to 4 distinct sizes
    for (auto& p : g_plans)
      if (p && p->size() == n_) {
        plan_ = p.get();
        return;
      }
    if (g_plans.size() >= 4) g_plans.erase(g_plans.begin());
    g_plans.push_back(std::make_unique<dsp::Fft>(n_));
    plan_ = g_plans.back().get();
  }
  const dsp::Fft& get() const { return *plan_; }

 private:
  std::size_t n_;
  dsp::Fft* plan_{nullptr};
};

}  // namespace

void ofdm_modulate(const OfdmParams& p, const OfdmGrid& grid, cvec& time_out) {
  if (grid.n_sc != p.occupied_sc() || grid.n_sym < p.n_sym)
    throw std::runtime_error("ofdm_modulate: grid size mismatch");

  ScopedPlan plan(p.n_fft);
  const dsp::Fft& fft = plan.get();

  time_out.assign(static_cast<std::size_t>(p.slot_samples()), cf(0.f, 0.f));
  std::vector<cf> buf(static_cast<std::size_t>(p.n_fft));
  std::size_t pos = 0;
  for (int l = 0; l < p.n_sym; ++l) {
    std::fill(buf.begin(), buf.end(), cf(0.f, 0.f));
    const int off = p.fft_offset();
    for (int k = 0; k < grid.n_sc; ++k) {
      // occupied subcarriers sit at absolute FFT bins [off, off+n_sc), centered on DC after fftshift
      const int b = dsp::fftshift_index(k + off - p.n_fft / 2, p.n_fft);
      buf[static_cast<std::size_t>(b)] = grid.at(l, k);
    }
    fft.inverse(buf.data());
    const int cp = p.cp_len(l);
    for (int i = 0; i < cp; ++i) time_out[pos++] = buf[static_cast<std::size_t>(p.n_fft - cp + i)];
    for (int i = 0; i < p.n_fft; ++i) time_out[pos++] = buf[static_cast<std::size_t>(i)];
  }
}

void ofdm_demodulate(const OfdmParams& p, const cvec& time_in, OfdmGrid& grid_out) {
  if (time_in.size() < static_cast<std::size_t>(p.slot_samples()))
    throw std::runtime_error("ofdm_demodulate: input too short");

  ScopedPlan plan(p.n_fft);
  const dsp::Fft& fft = plan.get();

  grid_out.resize(p.n_sym, p.occupied_sc());
  std::vector<cf> buf(static_cast<std::size_t>(p.n_fft));
  std::size_t pos = 0;
  const int off = p.fft_offset();
  for (int l = 0; l < p.n_sym; ++l) {
    const int cp = p.cp_len(l);
    pos += static_cast<std::size_t>(cp);  // drop CP
    for (int i = 0; i < p.n_fft; ++i) buf[static_cast<std::size_t>(i)] = time_in[pos + static_cast<std::size_t>(i)];
    pos += static_cast<std::size_t>(p.n_fft);
    fft.forward(buf.data());
    for (int k = 0; k < grid_out.n_sc; ++k) {
      const int b = dsp::fftshift_index(k + off - p.n_fft / 2, p.n_fft);
      grid_out.at(l, k) = buf[static_cast<std::size_t>(b)];
    }
  }
}

}  // namespace phy::nr
