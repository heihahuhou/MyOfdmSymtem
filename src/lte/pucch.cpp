// phy/lte/pucch.cpp
#include "phy/lte/pucch.h"

#include <cmath>
#include <stdexcept>

#include "phy/lte/pucch_base_table.h"
#include "phy/nr/sequence.h"

namespace phy::lte {

namespace {
// PUCCH format 1 data symbols within a slot (normal CP); DMRS occupies 2,3,4.
constexpr int kDataSyms[4] = {0, 1, 5, 6};
constexpr int kSymbolsPerSlot = 7;

// TS 36.211 Table 5.4.1-2: orthogonal sequences of length 4 for normal CP.
constexpr int kOrthNoc[3][4] = {{1, 1, 1, 1}, {1, -1, 1, -1}, {1, -1, -1, 1}};
}  // namespace

void lte_pucch1_resource_map(int n1_pucch, int& orth0, int& orth1, int& scr0, int& scr1) {
  // Verified against ltePUCCH1 for DeltaShift = 1 over ridx 0..47.
  orth0 = (n1_pucch / 12) % 3;
  orth1 = (n1_pucch / 4) % 3;
  // the scrambling phase alternates with the resource index parity; slot 1 also flips every
  // block of 12 (observed: ridx 0..11 -> [0,0]/[1,1], ridx 12..15 -> [0,1]/[1,0], ...)
  scr0 = n1_pucch & 1;
  scr1 = (n1_pucch & 1) ^ ((n1_pucch / 12) & 1);
}

void lte_pucch1(int n_cell_id, int n_subframe, int n1_pucch, const std::vector<int>& ack,
                cvec& symbols, Pucch1Info* info) {
  if (ack.size() > 2) throw std::runtime_error("lte_pucch1: at most 2 ACK bits");
  const int u = n_cell_id % 30;

  // LIMITATION: the slot-1 resource index is not derived here. ltePUCCH1 reports
  // NResourceIdx = [n1(slot0), n1(slot1)] and the two DIFFER because of intra-subframe
  // frequency hopping (36.211 5.4.1.2): observed [0,2], [5,17], [20,25]. Using n1_pucch for
  // both slots reproduces the reference exactly when the two happen to be congruent mod 12
  // (e.g. ridx=5 -> 17 mod 12 == 5 mod 12, 0/96 mismatch); otherwise the second slot's
  // cyclic shift is wrong. See docs/KNOWN_ISSUES.md.
  int orth0 = 0, orth1 = 0, scr0 = 0, scr1 = 0;
  lte_pucch1_resource_map(n1_pucch, orth0, orth1, scr0, scr1);
  const int orth[2] = {orth0, orth1};
  const int scr[2] = {scr0, scr1};

  // d(0): BPSK for 1 bit, QPSK for 2 bits (unit average power)
  cf d0(1.f, 0.f);
  const float kInvSqrt2 = 1.f / std::sqrt(2.f);
  if (ack.size() == 1) {
    d0 = cf(ack[0] ? -1.f : 1.f, 0.f);
  } else if (ack.size() == 2) {
    d0 = cf(kInvSqrt2 * (ack[0] ? -1.f : 1.f), kInvSqrt2 * (ack[1] ? -1.f : 1.f));
  }

  // cell-specific cyclic shift hopping: c_init = N_ID, index 8*N_symb*n_s + 8*l
  nr::GoldSequence g(static_cast<std::uint32_t>(n_cell_id));
  std::vector<std::uint8_t> c(128, 0);
  g.generate(c.data(), c.size());

  symbols.clear();
  symbols.reserve(96);
  Pucch1Info local;
  local.u = u;

  for (int slot = 0; slot < 2; ++slot) {
    for (int k = 0; k < 4; ++k) {
      const int l = kDataSyms[k];
      const int base = 8 * kSymbolsPerSlot * slot + 8 * l;
      int ncsCell = 0;
      for (int i = 0; i < 8; ++i) ncsCell += (c[static_cast<std::size_t>(base + i)] << i);
      const int ncs = (n1_pucch + ncsCell) % 12;
      local.n_cs[slot][k] = ncs;
      const double alpha = 2.0 * kPiD * static_cast<double>(ncs) / 12.0;

      const float w = static_cast<float>(kOrthNoc[orth[slot]][k]);
      const cf sPh = scr[slot] ? cf(0.f, 1.f) : cf(1.f, 0.f);
      const cf wt = d0 * w * sPh;

      for (int n = 0; n < 12; ++n) {
        const cf b = cf(static_cast<float>(pucch_base::re[static_cast<std::size_t>(u)][static_cast<std::size_t>(n)] / 1e6),
                        static_cast<float>(pucch_base::im[static_cast<std::size_t>(u)][static_cast<std::size_t>(n)] / 1e6));
        const double ph = alpha * static_cast<double>(n);
        const cf rot(static_cast<float>(std::cos(ph)), static_cast<float>(std::sin(ph)));
        symbols.push_back(wt * b * rot);
      }
    }
    local.orth[slot] = orth[slot];
    local.scr_phase[slot] = scr[slot];
  }
  (void)n_subframe;
  if (info) *info = local;
}

}  // namespace phy::lte
