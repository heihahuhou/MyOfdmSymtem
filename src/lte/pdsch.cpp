// phy/lte/pdsch.cpp
#include "phy/lte/pdsch.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "phy/nr/sequence.h"

namespace phy::lte {

namespace {

// CRS-bearing symbols within a slot (TS 36.211 Table 6.10.1-1, port 0).
std::vector<int> crs_symbols_in_slot(const LteOfdmParams& p) {
  if (p.extended_cp) return {0, 3};
  return {0, 4};
}

}  // namespace

void lte_crs_port0(const LteOfdmParams& p, int n_cell_id, std::vector<int>& indices, cvec& symbols) {
  const int nsc = p.occupied_sc();
  const int nsym = p.n_sym();
  const int nrb = p.n_rb;
  const int slotsPerSubframe = 2;

  indices.clear();
  symbols.clear();
  const std::vector<int> slotL = crs_symbols_in_slot(p);

  for (int ns = 0; ns < slotsPerSubframe; ++ns) {
    for (int li = 0; li < static_cast<int>(slotL.size()); ++li) {
      const int lInSlot = slotL[static_cast<std::size_t>(li)];
      const int l = ns * p.slot_symbols() + lInSlot;

      // TS 36.211 6.10.1.1: pseudo-random sequence c_init
      const int cpFlag = p.extended_cp ? 0 : 1;
      const std::uint32_t cinit = ((1u << 10) *
                                       static_cast<std::uint32_t>(7 * (ns + 1) + lInSlot + 1) *
                                       static_cast<std::uint32_t>(2 * n_cell_id + 1) +
                                   static_cast<std::uint32_t>(2 * n_cell_id + cpFlag)) &
                                  ((1u << 31) - 1u);
      nr::GoldSequence g(cinit);
      // TS 36.211 6.10.1.2: the CRS sequence index is m' = m + N_RB^max,DL - N_RB^DL, i.e.
      // the sequence is always generated over the maximum 110-RB bandwidth and this cell's
      // band picks a slice of it. Omitting this offset makes the symbols wrong even though
      // the RE positions are right.
      constexpr int kNrbMax = 110;
      const int nrbOffset = kNrbMax - nrb;
      const int mMax = 2 * nrb;                              // CRS REs per symbol
      const int seqBits = 2 * (nrbOffset + mMax) + 2;        // covers all m' we touch
      bvec bits(static_cast<std::size_t>(seqBits));
      g.generate(bits.data(), bits.size());

      // v depends on the symbol; v_shift = N_cell_ID mod 6
      const int v = (lInSlot == 0) ? 0 : 3;
      const int vShift = n_cell_id % 6;
      const float kInvSqrt2 = 1.f / std::sqrt(2.f);

      for (int m = 0; m < mMax; ++m) {
        const int k = 6 * m + ((v + vShift) % 6);
        if (k >= nsc) continue;
        const int mp = nrbOffset + m;
        const float re = 1.f - 2.f * static_cast<float>(bits[static_cast<std::size_t>(2 * mp)]);
        const float im = 1.f - 2.f * static_cast<float>(bits[static_cast<std::size_t>(2 * mp + 1)]);
        symbols.push_back(cf(kInvSqrt2 * re, kInvSqrt2 * im));
        indices.push_back(l * nsc + k);
      }
      (void)nsym;
    }
  }
}

void lte_pdsch_re_indices(const LteOfdmParams& p, int n_cell_id, int n_pdcch_sym, std::vector<int>& idx) {
  const int nsc = p.occupied_sc();
  const int nsym = p.n_sym();

  // mark CRS positions
  std::vector<int> crsIdx;
  cvec crsSym;
  lte_crs_port0(p, n_cell_id, crsIdx, crsSym);
  std::vector<char> used(static_cast<std::size_t>(nsym) * static_cast<std::size_t>(nsc), 0);
  for (int i : crsIdx) used[static_cast<std::size_t>(i)] = 1;

  idx.clear();
  for (int l = 0; l < nsym; ++l) {
    if (l < n_pdcch_sym) continue;  // control region
    for (int k = 0; k < nsc; ++k) {
      const int lin = l * nsc + k;
      if (!used[static_cast<std::size_t>(lin)]) idx.push_back(lin);
    }
  }
}

void lte_pdsch_scramble(bvec& bits, int rnti, int q, int ns) {
  const std::uint32_t cinit =
      (static_cast<std::uint32_t>(rnti) * 16384u + static_cast<std::uint32_t>(q) * 8192u +
       static_cast<std::uint32_t>(ns / 2)) &
      ((1u << 31) - 1u);
  nr::GoldSequence g(cinit);
  for (auto& b : bits) b ^= g.next();
}

void lte_pdsch_descramble_llr(fvec& llr, int rnti, int q, int ns) {
  const std::uint32_t cinit =
      (static_cast<std::uint32_t>(rnti) * 16384u + static_cast<std::uint32_t>(q) * 8192u +
       static_cast<std::uint32_t>(ns / 2)) &
      ((1u << 31) - 1u);
  nr::GoldSequence g(cinit);
  for (std::size_t i = 0; i < llr.size(); ++i)
    if (g.next()) llr[i] = -llr[i];
}

}  // namespace phy::lte
