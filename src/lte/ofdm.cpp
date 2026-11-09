// phy/lte/ofdm.cpp
#include "phy/lte/ofdm.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "phy/dsp/fft.h"

namespace phy::lte {

LteOfdmParams lte_ofdm_params(int n_rb, bool extended_cp) {
  LteOfdmParams p;
  p.n_rb = n_rb;
  p.extended_cp = extended_cp;

  // Bandwidth -> FFT size, matching lteOFDMInfo (which keeps a power-of-two grid: 75 RB
  // also resolves to 2048 rather than 1536).
  if (n_rb <= 6) p.n_fft = 128;
  else if (n_rb <= 15) p.n_fft = 256;
  else if (n_rb <= 25) p.n_fft = 512;
  else if (n_rb <= 50) p.n_fft = 1024;
  else if (n_rb <= 100) p.n_fft = 2048;
  else if (n_rb <= 110) p.n_fft = 2048;
  else throw std::runtime_error("lte_ofdm_params: n_rb out of range (1..110)");

  if (n_rb < 1) throw std::runtime_error("lte_ofdm_params: n_rb must be >= 1");
  if (p.occupied_sc() > p.n_fft) throw std::runtime_error("lte_ofdm_params: occupied subcarriers exceed FFT size");
  return p;
}

std::vector<int> lte_cp_lengths(const LteOfdmParams& p) {
  const int nsym = p.n_sym();
  std::vector<int> cp(static_cast<std::size_t>(nsym), 0);
  if (p.extended_cp) {
    // 6 symbols per slot, uniform CP = 512 * Nfft/2048
    const int base = 512 * p.n_fft / 2048;
    for (int l = 0; l < nsym; ++l) cp[static_cast<std::size_t>(l)] = base;
  } else {
    // 7 symbols per slot: the first symbol of each slot has the long CP
    const int longCp = 160 * p.n_fft / 2048;
    const int shortCp = 144 * p.n_fft / 2048;
    for (int l = 0; l < nsym; ++l) {
      const bool firstOfSlot = (l % kSlotSymbolsNormal) == 0;
      cp[static_cast<std::size_t>(l)] = firstOfSlot ? longCp : shortCp;
    }
  }
  return cp;
}

int lte_cp_samples(const LteOfdmParams& p, int l) {
  const int nsym = p.n_sym();
  int idx = l % nsym;
  if (idx < 0) idx += nsym;
  if (p.extended_cp) return 512 * p.n_fft / 2048;
  return ((idx % kSlotSymbolsNormal) == 0) ? (160 * p.n_fft / 2048) : (144 * p.n_fft / 2048);
}

void lte_ofdm_modulate(const LteOfdmParams& p, const LteGrid& grid, cvec& out) {
  if (grid.n_sym != p.n_sym() || grid.n_sc != p.occupied_sc())
    throw std::runtime_error("lte_ofdm_modulate: grid size mismatch");

  const int N = p.n_fft;
  const int off = (N - p.occupied_sc()) / 2;  // DC-centred placement
  dsp::Fft fft(static_cast<std::size_t>(N));
  std::vector<cf> buf(static_cast<std::size_t>(N));

  std::size_t total = 0;
  const std::vector<int> cp = lte_cp_lengths(p);
  for (int l = 0; l < grid.n_sym; ++l) total += static_cast<std::size_t>(N + cp[static_cast<std::size_t>(l)]);
  out.clear();
  out.reserve(total);

  for (int l = 0; l < grid.n_sym; ++l) {
    std::fill(buf.begin(), buf.end(), cf(0.f, 0.f));
    for (int k = 0; k < grid.n_sc; ++k) {
      const int bin = ((k + off - N / 2) % N + N) % N;  // subcarrier -> FFT bin
      buf[static_cast<std::size_t>(bin)] = grid.at(l, k);
    }
    fft.inverse(buf.data());  // includes the 1/N scaling
    const int cpLen = cp[static_cast<std::size_t>(l)];
    for (int i = N - cpLen; i < N; ++i) out.push_back(buf[static_cast<std::size_t>(i)]);
    for (int i = 0; i < N; ++i) out.push_back(buf[static_cast<std::size_t>(i)]);
  }
}

void lte_ofdm_demodulate(const LteOfdmParams& p, const cvec& in, LteGrid& grid) {
  const int N = p.n_fft;
  const int off = (N - p.occupied_sc()) / 2;
  dsp::Fft fft(static_cast<std::size_t>(N));
  std::vector<cf> buf(static_cast<std::size_t>(N));

  const std::vector<int> cp = lte_cp_lengths(p);
  std::size_t need = 0;
  for (int l = 0; l < p.n_sym(); ++l) need += static_cast<std::size_t>(N + cp[static_cast<std::size_t>(l)]);
  if (in.size() < need) throw std::runtime_error("lte_ofdm_demodulate: input too short");

  grid.resize(p.n_sym(), p.occupied_sc());
  std::size_t pos = 0;
  for (int l = 0; l < p.n_sym(); ++l) {
    pos += static_cast<std::size_t>(cp[static_cast<std::size_t>(l)]);  // skip CP
    for (int i = 0; i < N; ++i) buf[static_cast<std::size_t>(i)] = in[pos + static_cast<std::size_t>(i)];
    pos += static_cast<std::size_t>(N);
    fft.forward(buf.data());  // unscaled
    for (int k = 0; k < grid.n_sc; ++k) {
      const int bin = ((k + off - N / 2) % N + N) % N;
      grid.at(l, k) = buf[static_cast<std::size_t>(bin)];
    }
  }
}

}  // namespace phy::lte
