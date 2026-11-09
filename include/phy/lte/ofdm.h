// phy/lte/ofdm.h
// LTE OFDM (CP-OFDM) waveform, TS 36.211 6.12. The LTE numerology is a single 15 kHz
// subcarrier spacing; the FFT size follows the channel bandwidth and the cyclic prefix
// depends on the CP type (normal: 7 symbols/slot with one long CP per slot, extended:
// 6 symbols/slot with a uniform CP).
#pragma once

#include <array>
#include <vector>

#include "phy/common/types.h"

namespace phy::lte {

constexpr int kSlotSymbolsNormal = 7;    // symbols per slot, normal CP
constexpr int kSlotSymbolsExtended = 6;  // symbols per slot, extended CP
constexpr int kSubframeSlots = 2;
constexpr int kSymbolsPerFrame = 140;    // 10 subframes x 14 (normal CP)

struct LteOfdmParams {
  int n_rb = 50;
  bool extended_cp = false;
  int n_fft = 0;  // resolved by lte_ofdm_params()

  int occupied_sc() const { return n_rb * 12; }
  int n_sym() const { return kSubframeSlots * (extended_cp ? kSlotSymbolsExtended : kSlotSymbolsNormal); }
  int slot_symbols() const { return extended_cp ? kSlotSymbolsExtended : kSlotSymbolsNormal; }
  double sample_rate_hz() const { return static_cast<double>(n_fft) * 15000.0; }
  double scs_khz() const { return 15.0; }
};

// Fill n_fft (and validate n_rb) per the LTE bandwidth-to-FFT mapping.
LteOfdmParams lte_ofdm_params(int n_rb, bool extended_cp);

// Cyclic prefix length (in samples) for OFDM symbol `l` within a subframe.
int lte_cp_samples(const LteOfdmParams& p, int l);

// CP lengths for a whole subframe (14 or 12 entries).
std::vector<int> lte_cp_lengths(const LteOfdmParams& p);

// Resource grid: n_sym rows (OFDM symbols of one subframe) x n_sc columns (subcarriers).
struct LteGrid {
  int n_sym = 0;
  int n_sc = 0;
  std::vector<cf> data;

  void resize(int ns, int nsc) {
    n_sym = ns;
    n_sc = nsc;
    data.assign(static_cast<std::size_t>(ns) * static_cast<std::size_t>(nsc), cf(0.f, 0.f));
  }
  cf& at(int l, int k) { return data[static_cast<std::size_t>(l) * static_cast<std::size_t>(n_sc) + static_cast<std::size_t>(k)]; }
  const cf& at(int l, int k) const {
    return data[static_cast<std::size_t>(l) * static_cast<std::size_t>(n_sc) + static_cast<std::size_t>(k)];
  }
};

// CP-OFDM modulation / demodulation of one subframe.
void lte_ofdm_modulate(const LteOfdmParams& p, const LteGrid& grid, cvec& out);
void lte_ofdm_demodulate(const LteOfdmParams& p, const cvec& in, LteGrid& grid);

}  // namespace phy::lte
