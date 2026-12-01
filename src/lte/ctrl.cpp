// phy/lte/ctrl.cpp
#include "phy/lte/ctrl.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

#include "phy/coding/conv.h"
#include "phy/coding/crc.h"
#include "phy/coding/lte_segment.h"
#include "phy/lte/pdsch.h"
#include "phy/nr/modulation.h"
#include "phy/nr/sequence.h"

namespace phy::lte {

namespace {

// TS 36.212 Table 5.3.4-1: 32-bit <b0..b31> codewords for CFI = 1, 2, 3.
constexpr std::uint8_t kPcfichCw[3][32] = {
    {0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1},
    {1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0},
    {1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1}};

}  // namespace

const std::uint8_t* lte_pcfich_codeword(int cfi) {
  if (cfi < 1 || cfi > 3) throw std::runtime_error("lte_pcfich_codeword: CFI must be 1..3");
  return kPcfichCw[cfi - 1];
}

void lte_dci_encode(const std::uint8_t* dci, int K, int rnti, int outlen, bvec& out) {
  if (K <= 0) throw std::runtime_error("lte_dci_encode: empty DCI");

  // CRC16 attachment with the RNTI masking the parity bits MSB first (36.212 5.3.3.2)
  bvec bits(static_cast<std::size_t>(K));
  for (int i = 0; i < K; ++i) bits[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(dci[i] & 1);
  coding::crc_append(bits, coding::CrcType::CRC16);
  for (int i = 0; i < 16; ++i)
    bits[static_cast<std::size_t>(K + i)] ^= static_cast<std::uint8_t>((rnti >> (15 - i)) & 1);

  // tail-biting rate-1/3 convolutional coding, then rate matching
  bvec d3;
  coding::conv_encode(bits.data(), K + 16, d3);
  coding::lte_rate_match_conv(std::vector<std::int8_t>(d3.begin(), d3.end()), outlen, out);
}

bool lte_dci_decode(const float* llr, int outlen, int rnti, int K, bvec& dci) {
  const int Ktot = K + 16;
  std::vector<float> d3llr;
  coding::lte_rate_recover_conv(llr, outlen, Ktot, d3llr);

  // conv_decode expects the three streams concatenated (length 3*Ktot)
  bvec dec;
  coding::conv_decode(d3llr.data(), Ktot, dec);

  // unmask the CRC and check
  bvec payload(dec.begin(), dec.begin() + Ktot);
  for (int i = 0; i < 16; ++i)
    payload[static_cast<std::size_t>(K + i)] ^= static_cast<std::uint8_t>((rnti >> (15 - i)) & 1);
  if (!coding::crc_check(payload, coding::CrcType::CRC16)) return false;
  dci.assign(payload.begin(), payload.begin() + K);
  return true;
}

std::uint16_t lte_bch_crc_mask(int n_ports) {
  // TS 36.212 5.3.1.1: the PBCH CRC16 is XORed with an antenna-configuration-dependent
  // 16-bit sequence so that the UE can blind-detect the number of CRS ports.
  switch (n_ports) {
    case 1: return 0x0000u;
    case 2: return 0xFFFFu;
    case 4: return 0x5555u;
    default: throw std::runtime_error("lte_bch_crc_mask: n_ports must be 1, 2 or 4");
  }
}

void lte_bch_encode(const std::uint8_t* mib24, int n_ports, bvec& out1920) {
  const std::uint16_t mask = lte_bch_crc_mask(n_ports);

  bvec bits(24);
  for (int i = 0; i < 24; ++i) bits[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(mib24[i] & 1);
  coding::crc_append(bits, coding::CrcType::CRC16);
  for (int i = 0; i < 16; ++i)
    bits[static_cast<std::size_t>(24 + i)] ^= static_cast<std::uint8_t>((mask >> (15 - i)) & 1);

  bvec d3;
  coding::conv_encode(bits.data(), 40, d3);  // 120 bits
  coding::lte_rate_match_conv(std::vector<std::int8_t>(d3.begin(), d3.end()), 1920, out1920);
}

bool lte_bch_decode(const float* llr1920, int n_ports, bvec& mib24) {
  const std::uint16_t mask = lte_bch_crc_mask(n_ports);
  std::vector<float> d3llr;
  coding::lte_rate_recover_conv(llr1920, 1920, 40, d3llr);
  bvec dec;
  coding::conv_decode(d3llr.data(), 40, dec);

  bvec payload(dec.begin(), dec.begin() + 40);
  for (int i = 0; i < 16; ++i)
    payload[static_cast<std::size_t>(24 + i)] ^= static_cast<std::uint8_t>((mask >> (15 - i)) & 1);
  if (!coding::crc_check(payload, coding::CrcType::CRC16)) return false;
  mib24.assign(payload.begin(), payload.begin() + 24);
  return true;
}

void lte_pbch_indices(int n_rb, int n_cell_id, bool extended_cp, std::vector<int>& re,
                      std::vector<int>& ks, std::vector<int>& ls) {
  const int n_sc = 12 * n_rb;
  const int centre = n_sc / 2;
  const int half = 36;  // 72 subcarriers = 6 RB
  const int vShift = n_cell_id % 6;

  // PBCH symbols within the subframe (slot 1 of subframe 0)
  std::vector<int> pbchSym;
  if (extended_cp) pbchSym = {6, 7, 8, 9};
  else pbchSym = {7, 8, 9, 10};

  // CRS-bearing symbols for 4 antenna ports (ports 0/1: l = 0,4 per slot; ports 2/3: l = 1)
  const int slotSyms = extended_cp ? 6 : 7;
  const std::vector<int> crsInSlot = extended_cp ? std::vector<int>{0, 1, 3, 4} : std::vector<int>{0, 1, 4};

  re.clear(); ks.clear(); ls.clear();
  for (int l : pbchSym) {
    const int lInSlot = l % slotSyms;
    bool hasCrs = false;
    for (int c : crsInSlot)
      if (c == lInSlot) hasCrs = true;

    for (int k = centre - half; k < centre + half; ++k) {
      if (k < 0 || k >= n_sc) continue;
      // In a 4-port CRS symbol the excluded subcarriers are k = 6m+v and 6m+v+3, i.e. every
      // third subcarrier starting at v.
      if (hasCrs && ((k - vShift) % 3 == 0)) continue;
      re.push_back(l * n_sc + k);
      ks.push_back(k);
      ls.push_back(l);
    }
  }
}

void lte_pbch_scramble(bvec& bits, int n_cell_id) {
  // 36.211 6.6.1: c_init = N_ID^cell.
  const std::uint32_t cinit = static_cast<std::uint32_t>(n_cell_id) & 0x7FFFFFFFu;
  nr::GoldSequence g(cinit);
  for (auto& b : bits) b ^= g.next();
}

void lte_pbch_descramble_llr(fvec& llr, int n_cell_id) {
  const std::uint32_t cinit = static_cast<std::uint32_t>(n_cell_id) & 0x7FFFFFFFu;
  nr::GoldSequence g(cinit);
  for (std::size_t i = 0; i < llr.size(); ++i)
    if (g.next()) llr[i] = -llr[i];
}

void lte_phich(int n_group, int n_seq, int hi, int n_cell_id, int ns, cvec& symbols) {
  // The 12 PHICH symbols depend only on (n_seq, hi, N_ID, n_s): the GROUP INDEX does NOT
  // change them, it only selects which 3 REGs carry them. Verified against ltePHICH at
  // 50 RB (2 groups): group 0's and group 1's symbol blocks are identical for the same
  // (n_seq, hi). Earlier "group 1 doesn't match" was an artefact of testing at 25 RB, where
  // ltePHICHInfo reports NGroups = 1 so group 1 does not exist.
  (void)n_group;
  if (n_seq < 0 || n_seq > 7) throw std::runtime_error("lte_phich: n_seq must be 0..7");

  // TS 36.211 Table 6.9.1-2 orthogonal sequences (normal CP, N_SF = 4): indices 0..3 are
  // the length-4 Walsh codes; indices 4..7 are the same codes multiplied by j, i.e. the
  // second PHICH of each code pair lives on the Q branch (I/Q multiplexing, 8 PHICHs per
  // group).
  static const int kW[4][4] = {{1, 1, 1, 1}, {1, -1, 1, -1}, {1, 1, -1, -1}, {1, -1, -1, 1}};
  const int nOrth = n_seq % 4;
  const bool qBranch = n_seq >= 4;

  // 3 repetitions of the HI bit, then scrambling (36.211 6.9.1)
  const std::uint32_t cinit =
      ((static_cast<std::uint32_t>(ns / 2) + 1u) * (2u * static_cast<std::uint32_t>(n_cell_id) + 1u) * 512u +
       static_cast<std::uint32_t>(n_cell_id)) &
      ((1u << 31) - 1u);
  nr::GoldSequence g(cinit);
  std::uint8_t c[12];
  g.generate(c, 12);

  const double k = 1.0 / std::sqrt(2.0);
  symbols.resize(12);
  for (int i = 0; i < 12; ++i) {
    const int bit = (hi & 1) ^ c[i];
    const int sign = (1 - 2 * bit) * kW[nOrth][i % 4];
    const float v = static_cast<float>(sign * k);
    // BPSK base symbol (1+j)/sqrt(2) scaled by sign; for n_seq >= 4 the whole chip is
    // multiplied by j (Table 6.9.1-2): j*(v+jv) = -v+jv.
    symbols[static_cast<std::size_t>(i)] = qBranch ? cf(-v, v) : cf(v, v);
  }
}

void lte_pdcch_scramble(bvec& bits, int n_cell_id, int ns) {
  const std::uint32_t cinit =
      (static_cast<std::uint32_t>(ns / 2) * 512u + static_cast<std::uint32_t>(n_cell_id)) & ((1u << 31) - 1u);
  nr::GoldSequence g(cinit);
  for (auto& b : bits) b ^= g.next();
}

void lte_pdcch_descramble_llr(fvec& llr, int n_cell_id, int ns) {
  const std::uint32_t cinit =
      (static_cast<std::uint32_t>(ns / 2) * 512u + static_cast<std::uint32_t>(n_cell_id)) & ((1u << 31) - 1u);
  nr::GoldSequence g(cinit);
  for (std::size_t i = 0; i < llr.size(); ++i)
    if (g.next()) llr[i] = -llr[i];
}

// TS 36.212 Table 5.1.4-2: inter-column permutation for the convolutional sub-block
// interleaver (C_subblock^CC = 32). This is the interleaver used for PDCCH quadruplets
// (36.211 6.8.5), NOT the Turbo one (Table 5.1.4-1 which starts 0,16,8,...).
constexpr std::array<int, 32> kPdcchPerm = {1,  17, 9,  25, 5,  21, 13, 29, 3,  19, 11, 27, 7,  23, 15, 31,
                                            0,  16, 8,  24, 4,  20, 12, 28, 2,  18, 10, 26, 6,  22, 14, 30};

// Sub-block interleaver on symbol quadruplets (36.212 5.1.4.2.1, "bit" -> "quadruplet").
// Input: n_quad quadruplets -> row-major into R x 32 matrix, column-permuted, read
// column-major. Returns a permutation pi where out[i] = input index of the i-th output
// quadruplet.
std::vector<int> pdcch_subblock_interleave(int n_quad) {
  const int C = 32;
  const int R = (n_quad + C - 1) / C;
  std::vector<int> pi;
  pi.reserve(static_cast<std::size_t>(n_quad));
  for (int c = 0; c < C; ++c) {
    const int srcCol = kPdcchPerm[static_cast<std::size_t>(c)];
    for (int r = 0; r < R; ++r) {
      const int idx = r * C + srcCol;
      if (idx < n_quad) pi.push_back(idx);
    }
  }
  return pi;
}

// Build the control-region REG list for the first OFDM symbol (l = 0) following clause
// 6.2.4: with 1 CRS port (UE assumes ports 0/1 for mapping) the symbol carries
// 2 REGs per RB. Each REG spans a 6-subcarrier window [6m, 6m+6) and holds the 4 usable REs
// (the 2 CRS REs at k ≡ v_shift mod 3 within the window are skipped). REG anchor = 6m.
// `regs` receives each REG's 4 usable subcarrier indices, in increasing k.
void build_symbol0_regs(const LteOfdmParams& p, int n_cell_id, std::vector<std::vector<int>>& regs) {
  const int n_sc = p.occupied_sc();
  const int v_shift = n_cell_id % 6;
  regs.clear();
  const int n_reg_sym0 = 2 * p.n_rb;  // 2 REGs per RB in symbol 0
  for (int m = 0; m < n_reg_sym0; ++m) {
    const int a = 6 * m;  // anchor
    if (a >= n_sc) break;
    std::vector<int> g;
    for (int k = a; k < a + 6 && k < n_sc; ++k)
      if ((k - v_shift) % 3 != 0) g.push_back(k);  // skip the 2 CRS REs
    if (g.size() == 4) regs.push_back(std::move(g));
  }
}

void lte_pdcch_reg_indices(const LteOfdmParams& p, int n_cell_id, int n_pdcch_sym,
                           std::vector<std::vector<int>>& regs, std::vector<int>& pcfich_regs,
                           std::vector<int>& phich_regs, int cce_start, int al, std::vector<int>& re) {
  const int n_sc = p.occupied_sc();
  const int v_shift = n_cell_id % 6;

  // --- Control-region REG list (clause 6.2.4), frequency-first over symbols ---------------
  // Symbol 0: 2 REGs/RB (CRS-bearing). Symbols 1..n_pdcch_sym-1 (1/2 CRS ports): 3 REGs/RB,
  // each 4 consecutive usable subcarriers (no CRS in these symbols for 1/2 ports).
  // We store every REG's 4 linear RE indices and its anchor (k for symbol 0, else the
  // lowest subcarrier), in the clause 6.8.5 numbering order (k' outer, l' inner).
  regs.clear();
  std::vector<int> reg_sym;  // OFDM symbol l of each REG (for PCFICH/PHICH which live in l=0)

  std::vector<int> crsIdx;
  cvec crsSym;
  lte_crs_port0(p, n_cell_id, crsIdx, crsSym);
  std::vector<char> crsUsed(static_cast<std::size_t>(p.n_sym()) * static_cast<std::size_t>(n_sc), 0);
  for (int i : crsIdx) crsUsed[static_cast<std::size_t>(i)] = 1;

  for (int l = 0; l < n_pdcch_sym; ++l) {
    if (l == 0) {
      // 2 REGs per RB in a CRS-bearing symbol (6-subcarrier windows split by CRS)
      std::vector<std::vector<int>> s0;
      build_symbol0_regs(p, n_cell_id, s0);
      for (auto& g : s0) {
        std::vector<int> lin(g);  // linear index = k (symbol 0)
        regs.push_back(std::move(lin));
        reg_sym.push_back(0);
      }
    } else {
      // 3 REGs per RB, each 4 consecutive subcarriers (no CRS for 1/2 ports in l>=1)
      for (int k = 0; k < n_sc; ++k) {
        const int lin = l * n_sc + k;
        if (crsUsed[static_cast<std::size_t>(lin)]) continue;
        // group runs of 4
      }
      // simpler: walk k, collect runs of 4 usable subcarriers
      std::vector<int> run;
      for (int k = 0; k < n_sc; ++k) {
        const int lin = l * n_sc + k;
        if (crsUsed[static_cast<std::size_t>(lin)]) { run.clear(); continue; }
        run.push_back(lin);
        if (static_cast<int>(run.size()) == 4) {
          regs.push_back(run);
          reg_sym.push_back(l);
          run.clear();
        }
      }
    }
  }
  const int n_reg = static_cast<int>(regs.size());

  // --- PCFICH REG positions (36.211 6.7.4), all in symbol 0 -------------------------------
  // Anchor k_bar = (N_sc^RB/2) * (N_ID mod 2*N_RB) = 6 * (N_ID mod 2*N_RB); the other three
  // at +floor(j*N_RB/2)*6, modulo N_RB*N_sc^RB. Each anchor (a multiple of 6) is the anchor
  // of a symbol-0 REG (6-subcarrier window starting at a multiple of 6).
  pcfich_regs.clear();
  {
    const int kbar = (6 * (n_cell_id % (2 * p.n_rb))) % n_sc;
    std::vector<int> anchor4;
    for (int j = 0; j < 4; ++j) anchor4.push_back((kbar + (j * p.n_rb / 2) * 6) % n_sc);
    // Match each anchor to the symbol-0 REG whose window starts at that multiple of 6.
    for (int a : anchor4) {
      for (int i = 0; i < n_reg; ++i) {
        if (reg_sym[static_cast<std::size_t>(i)] != 0 || regs[static_cast<std::size_t>(i)].empty()) continue;
        const int first_k = regs[static_cast<std::size_t>(i)][0] % n_sc;
        // the window [a, a+6) contains a CRS at `a` only if a ≡ v_shift (mod 6); the first
        // usable RE is a+1 when a≡v_shift else a itself is usable. Instead, detect the REG by
        // checking that the anchor a lies within the REG's 6-subcarrier span.
        const int span_lo = (first_k / 6) * 6;
        if (span_lo == a) {
          pcfich_regs.push_back(i);
          break;
        }
      }
    }
  }

  // --- PHICH REG positions (36.211 6.9.5, normal duration, all in symbol 0) ----------------
  // n0 = number of symbol-0 REGs not used by PCFICH = 2*N_RB - 4. PHICH group m occupies
  // n_bar_i = (N_ID + m + floor(i*n0/3)) mod n0 for i = 0,1,2, counted over the PCFICH-free
  // symbol-0 REGs in increasing frequency.
  // N_group = ceil(Ng * N_RB / 8). With Ng = 1/6 (Sixth) this is ceil(N_RB / 48).
  const int n_group = (p.n_rb + 47) / 48;  // ceil(N_RB / 48) for Ng = 1/6
  phich_regs.clear();
  {
    // symbol-0 REGs excluding PCFICH, in increasing frequency
    std::vector<int> sym0_free;
    for (int i = 0; i < n_reg; ++i)
      if (reg_sym[static_cast<std::size_t>(i)] == 0 &&
          std::find(pcfich_regs.begin(), pcfich_regs.end(), i) == pcfich_regs.end())
        sym0_free.push_back(i);
    const int n0 = static_cast<int>(sym0_free.size());
    for (int m = 0; m < n_group; ++m)
      for (int i = 0; i < 3; ++i) {
        const int nb = ((n_cell_id + m + (i * n0) / 3) % n0 + n0) % n0;
        if (nb < static_cast<int>(sym0_free.size())) phich_regs.push_back(sym0_free[static_cast<std::size_t>(nb)]);
      }
  }

  std::vector<char> occupied(static_cast<std::size_t>(n_reg), 0);
  for (int idx : pcfich_regs) occupied[static_cast<std::size_t>(idx)] = 1;
  for (int idx : phich_regs) occupied[static_cast<std::size_t>(idx)] = 1;

  // --- Free REGs, in order --------------------------------------------------------------
  std::vector<int> free_regs;
  for (int i = 0; i < n_reg; ++i)
    if (!occupied[static_cast<std::size_t>(i)]) free_regs.push_back(i);
  const int n_free = static_cast<int>(free_regs.size());

  // --- PDCCH quadruplet permutation: interleave + cyclic shift ---------------------------
  const std::vector<int> pi = pdcch_subblock_interleave(n_free);
  const int shift = n_cell_id % n_free;

  // cce (j) occupies quadruplets 9j..9j+8 (9 REGs per CCE) of the interleaved sequence.
  re.clear();
  for (int c = 0; c < al; ++c) {
    const int cce = cce_start + c;
    for (int r = 0; r < 9; ++r) {
      const int quad = cce * 9 + r;
      if (quad >= n_free) break;  // not enough REGs (should be caught earlier)
      const int w = pi[static_cast<std::size_t>(quad)];
      const int wb = (w + shift) % n_free;
      const int reg = free_regs[static_cast<std::size_t>(wb)];
      for (int idx : regs[static_cast<std::size_t>(reg)]) re.push_back(idx);
    }
  }
}

void lte_phich_reg_indices(const LteOfdmParams& p, int n_cell_id, int n_pdcch_sym,
                           const std::string& duration, int n_group, int m, std::vector<int>& re) {
  const int n_sc = p.occupied_sc();
  const bool extended_dur = (duration == "extended");
  if (extended_dur && n_pdcch_sym < 3)
    throw std::runtime_error("lte_phich_reg_indices: extended PHICH duration needs >=3 PDCCH symbols");

  // --- symbol-0 REG list (2 REGs/RB, CRS excluded), in increasing frequency -------------
  std::vector<std::vector<int>> s0;
  build_symbol0_regs(p, n_cell_id, s0);

  // --- PCFICH anchors (same as lte_pdcch_reg_indices) to exclude them from the PHICH REG
  // pool (clause 6.9.3 step 8 counts REGs "not assigned to PCFICH"). ---------------------
  const int kbar = (6 * (n_cell_id % (2 * p.n_rb))) % n_sc;
  std::vector<int> pcfich_anchor;
  for (int j = 0; j < 4; ++j) pcfich_anchor.push_back((kbar + (j * p.n_rb / 2) * 6) % n_sc);

  std::vector<int> sym0_free;  // indices into s0 (REGs not used by PCFICH)
  for (std::size_t i = 0; i < s0.size(); ++i) {
    const int span_lo = (s0[i][0] / 6) * 6;  // anchor of the 6-subcarrier window
    bool used = false;
    for (int a : pcfich_anchor)
      if (span_lo == a) { used = true; break; }
    if (!used) sym0_free.push_back(static_cast<int>(i));
  }
  const int n0 = static_cast<int>(sym0_free.size());

  re.clear();
  re.reserve(12);
  for (int i = 0; i < 3; ++i) {
    // n̄_i = (N_ID + m + floor(i·n0/3)) mod n0  (clause 6.9.3 step 8, normal duration).
    const int nb = ((n_cell_id + m + (i * n0) / 3) % n0 + n0) % n0;
    if (!extended_dur) {
      // normal duration: all 3 REGs in OFDM symbol 0.
      const auto& g = s0[static_cast<std::size_t>(sym0_free[static_cast<std::size_t>(nb)])];
      for (int k : g) re.push_back(k);  // linear index = k for symbol 0
    } else {
      // extended duration: REG i lives in OFDM symbol l'_i = (floor(m'/2) + i + 1) mod 2
      // (clause 6.9.3 step 7, non-MBSFN). Group m is assigned mapping-unit m' = m; the three
      // REGs span symbols {0,1,2} (i = 0,1,2 with floor(m/2)=0 for m<2). For simplicity and
      // because symbol indices only depend on i here, use l = i.
      const int l = i;  // symbols 0,1,2
      // symbol l (l>=1): REGs are runs of 4 consecutive subcarriers (no CRS for 1/2 ports).
      const int anchor_k = sym0_free[static_cast<std::size_t>(nb)] * 6;  // reuse frequency index
      const int k0 = (anchor_k % n_sc);
      for (int t = 0; t < 4; ++t) re.push_back(l * n_sc + ((k0 + t) % n_sc));
    }
  }
}

void lte_pcfich(int cfi, int n_cell_id, int ns, cvec& symbols) {
  const std::uint8_t* cw = lte_pcfich_codeword(cfi);
  bvec bits(cw, cw + 32);

  // TS 36.211 6.7.1: c_init = (floor(n_s/2) + 1) * (2*N_ID + 1) * 2^9 + N_ID
  // (note this differs from the PDCCH scrambling initialization)
  const std::uint32_t cinit =
      ((static_cast<std::uint32_t>(ns / 2) + 1u) * (2u * static_cast<std::uint32_t>(n_cell_id) + 1u) * 512u +
       static_cast<std::uint32_t>(n_cell_id)) &
      ((1u << 31) - 1u);
  nr::GoldSequence g(cinit);
  for (auto& b : bits) b ^= g.next();

  symbols.resize(16);
  nr::qam_modulate(bits, 16, nr::Qam::kQPSK, symbols.data());
}

}  // namespace phy::lte
