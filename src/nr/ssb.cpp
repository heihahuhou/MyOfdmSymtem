// phy/nr/ssb.cpp
#include "phy/nr/ssb.h"

#include <cmath>
#include <stdexcept>

#include "phy/nr/ssb_tables.h"

namespace phy::nr {

namespace {
constexpr int kSsbLen = 127;

inline int wrap127(int i) {
  int r = i % kSsbLen;
  return r < 0 ? r + kSsbLen : r;
}
}  // namespace

void pss_sequence(int ncellid, std::vector<std::int8_t>& out) {
  if (ncellid < 0 || ncellid > 1007) throw std::runtime_error("pss_sequence: bad ncellid");
  const int n2 = ncellid % 3;
  out.resize(static_cast<std::size_t>(kSsbLen));
  for (int n = 0; n < kSsbLen; ++n)
    out[static_cast<std::size_t>(n)] =
        ssb_tables::d_pss[static_cast<std::size_t>(wrap127(43 * n2 + n))];
}

void sss_sequence(int ncellid, std::vector<std::int8_t>& out) {
  if (ncellid < 0 || ncellid > 1007) throw std::runtime_error("sss_sequence: bad ncellid");
  const int n1 = ncellid / 3;
  const int n2 = ncellid % 3;
  const int m0 = 15 * (n1 / 112) + 5 * n2;
  const int m1 = n1 % 112;
  out.resize(static_cast<std::size_t>(kSsbLen));
  for (int n = 0; n < kSsbLen; ++n) {
    const std::int8_t a = ssb_tables::d_sss0[static_cast<std::size_t>(wrap127(m0 + n))];
    const std::int8_t b = ssb_tables::d_sss1[static_cast<std::size_t>(wrap127(m1 + n))];
    out[static_cast<std::size_t>(n)] = static_cast<std::int8_t>(a * b);
  }
}

void ssb_place_pss_sss(int ncellid, OfdmGrid& grid, int pss_sym, int sc_offset) {
  std::vector<std::int8_t> seq;
  if (pss_sym >= 0 && pss_sym < grid.n_sym) {
    pss_sequence(ncellid, seq);
    for (int n = 0; n < kSsbLen; ++n) {
      const int k = sc_offset + n;
      if (k >= 0 && k < grid.n_sc) grid.at(pss_sym, k) = cf(static_cast<float>(seq[static_cast<std::size_t>(n)]), 0.f);
    }
  }
  if (pss_sym + 2 < grid.n_sym) {
    sss_sequence(ncellid, seq);
    for (int n = 0; n < kSsbLen; ++n) {
      const int k = sc_offset + n;
      if (k >= 0 && k < grid.n_sc)
        grid.at(pss_sym + 2, k) = cf(static_cast<float>(seq[static_cast<std::size_t>(n)]), 0.f);
    }
  }
}

CellIdResult ssb_detect_cell_id(const cvec& pss_rx, const cvec& sss_rx) {
  if (pss_rx.size() != static_cast<std::size_t>(kSsbLen) || sss_rx.size() != static_cast<std::size_t>(kSsbLen))
    throw std::runtime_error("ssb_detect_cell_id: expected 127-length inputs");

  // 1) N_ID2 from the PSS (3 hypotheses)
  int best_n2 = 0;
  float best_pss = -1.f;
  std::vector<std::int8_t> seq;
  for (int n2 = 0; n2 < 3; ++n2) {
    pss_sequence(n2, seq);  // ncellid % 3 == n2 for ncellid == n2
    cf acc(0.f, 0.f);
    for (int n = 0; n < kSsbLen; ++n)
      acc += pss_rx[static_cast<std::size_t>(n)] * static_cast<float>(seq[static_cast<std::size_t>(n)]);
    const float m = std::abs(acc);
    if (m > best_pss) {
      best_pss = m;
      best_n2 = n2;
    }
  }

  // 2) N_ID1 from the SSS (336 hypotheses) given N_ID2
  int best_n1 = 0;
  float best_sss = -1.f;
  for (int n1 = 0; n1 < 336; ++n1) {
    const int ncellid = n1 * 3 + best_n2;
    sss_sequence(ncellid, seq);
    cf acc(0.f, 0.f);
    for (int n = 0; n < kSsbLen; ++n)
      acc += sss_rx[static_cast<std::size_t>(n)] * static_cast<float>(seq[static_cast<std::size_t>(n)]);
    const float m = std::abs(acc);
    if (m > best_sss) {
      best_sss = m;
      best_n1 = n1;
    }
  }

  CellIdResult r;
  r.nid2 = best_n2;
  r.nid1 = best_n1;
  r.ncellid = best_n1 * 3 + best_n2;
  r.pss_metric = best_pss;
  r.sss_metric = best_sss;
  return r;
}

}  // namespace phy::nr
