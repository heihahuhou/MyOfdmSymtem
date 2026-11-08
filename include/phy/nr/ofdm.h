// phy/nr/ofdm.h
// CP-OFDM waveform (NR mainline; LTE reuses the same OFDM parameters with mu=0 and the
// same CP rule).
// Spec: TS 38.211 5.3 (CP-OFDM baseband signal generation) and 5.3.1 (CP length).
#pragma once

#include <string>
#include <vector>

#include "phy/common/types.h"
#include "phy/dsp/fft.h"

namespace phy::nr {

// Subcarrier spacing configuration (numerology), TS 38.211 4.3.2
struct Numerology {
  int mu = 0;
  float scs_khz() const { return 15.f * static_cast<float>(1 << mu); }
  double symbol_us() const { return 1000.0 / (static_cast<double>(1 << mu) * 15.0); }
  int slot_symbols() const { return mu == 2 ? 14 : 14; }  // 14 for normal CP (always)
  static Numerology from_scs_khz(int scs_khz);
};

// CP length (samples), per TS 38.211 5.3.1:
//   N_CP = 144*kappa*2^-mu + 16*kappa   (l = 0 or l = 7*2^mu)
// Converted to the sample rate Fs = N_fft * SCS:
//   normal = 144 * N_fft / 2048
//   extra  = 16 * 2^mu * N_fft / 2048  (first symbol only)
int cp_samples(int n_fft, int mu, int l);

struct OfdmParams {
  int n_fft = 2048;                 // FFT size
  int mu = 0;                       // numerology index (subcarrier spacing)
  int n_rb = 100;                   // occupied RBs (determines occupied subcarriers 12*n_rb)
  int n_sym = 14;                   // OFDM symbols per slot
  bool extended_cp = false;         // NR supports extended CP only at 60 kHz (12 symbols); reserved

  float scs_khz() const { return 15.f * static_cast<float>(1 << mu); }
  double sample_rate_hz() const { return static_cast<double>(n_fft) * 1000.0 * scs_khz(); }
  int occupied_sc() const { return n_rb * 12; }
  int fft_offset() const { return (n_fft - occupied_sc()) / 2; }
  int cp_len(int l) const { return extended_cp ? n_fft / 4 : cp_samples(n_fft, mu, l); }
  int slot_samples() const;
};

// RE grid: rows = symbols l in [0, n_sym), columns = occupied subcarriers k in [0, 12*n_rb)
// (k ascending = low to high frequency)
struct OfdmGrid {
  int n_sym = 0;
  int n_sc = 0;
  cvec data;  // size n_sym * n_sc, row-major
  void resize(int sym, int sc) {
    n_sym = sym;
    n_sc = sc;
    data.assign(static_cast<std::size_t>(sym) * static_cast<std::size_t>(sc), cf(0.f, 0.f));
  }
  cf& at(int l, int k) { return data[static_cast<std::size_t>(l) * n_sc + k]; }
  const cf& at(int l, int k) const { return data[static_cast<std::size_t>(l) * n_sc + k]; }
};

// Modulate: RE grid -> time-domain samples (with CP)
void ofdm_modulate(const OfdmParams& p, const OfdmGrid& grid, cvec& time_out);
// Demodulate: time-domain samples -> RE grid (exact inverse of ofdm_modulate)
void ofdm_demodulate(const OfdmParams& p, const cvec& time_in, OfdmGrid& grid_out);

}  // namespace phy::nr
