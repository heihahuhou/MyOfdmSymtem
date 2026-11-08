// phy/coding/segment.cpp
#include "phy/coding/segment.h"

#include <stdexcept>

#include "phy/coding/crc.h"
#include "phy/coding/nr_tables.h"

namespace phy::coding {

LdpcSegInfo ldpc_segmentation_info(int B, int bgn) {
  if (B < 0 || (bgn != 1 && bgn != 2)) throw std::runtime_error("ldpc_segmentation_info: bad inputs");

  LdpcSegInfo s;
  s.B = B;
  s.bgn = bgn;

  const int Kcb = (bgn == 1) ? 8448 : 3840;
  int L, C, Bd;
  if (B <= Kcb) {
    L = 0;
    C = 1;
    Bd = B;
  } else {
    L = 24;
    C = (B + (Kcb - L) - 1) / (Kcb - L);  // ceil(B/(Kcb-L))
    Bd = B + C * L;
  }

  const int Kd = (Bd + C - 1) / C;    // ceil(Bd/C)

  int Kb;
  if (bgn == 1) {
    Kb = 22;
  } else {
    if (B > 640) Kb = 10;
    else if (B > 560) Kb = 9;
    else if (B > 192) Kb = 8;
    else Kb = 6;
  }

  int Zc = 0;
  for (auto z : nr_tables::lifting_sizes)
    if (Kb * z >= Kd) {
      Zc = z;
      break;
    }
  if (Zc == 0) throw std::runtime_error("ldpc_segmentation_info: no lifting size found");

  const int K = (bgn == 1) ? 22 * Zc : 10 * Zc;

  s.C = C;
  s.K = K;
  s.Zc = Zc;
  s.Kb = Kb;
  s.Kd = Kd;
  s.L = L;
  s.F = K - Kd;
  return s;
}

void ldpc_segment(const std::uint8_t* tb, int B, int bgn, std::vector<bvec>& cbs) {
  const LdpcSegInfo s = ldpc_segmentation_info(B, bgn);
  cbs.assign(static_cast<std::size_t>(s.C), bvec());

  if (s.C == 1) {
    bvec& cb = cbs[0];
    cb.assign(tb, tb + B);
    cb.resize(static_cast<std::size_t>(s.K), 0);  // append filler zeros
    return;
  }

  const int cbz = (B + s.C - 1) / s.C;
  for (int c = 0; c < s.C; ++c) {
    bvec cb;
    cb.reserve(static_cast<std::size_t>(s.K));
    for (int i = 0; i < cbz; ++i) {
      const int idx = c * cbz + i;
      cb.push_back(idx < B ? tb[idx] : 0);  // last block zero-padded
    }
    crc_append(cb, CrcType::CRC24B);
    cb.resize(static_cast<std::size_t>(s.K), 0);  // filler
    cbs[static_cast<std::size_t>(c)] = std::move(cb);
  }
}

void ldpc_desegment(const std::vector<bvec>& cbs, int B, int bgn, bvec& tb) {
  const LdpcSegInfo s = ldpc_segmentation_info(B, bgn);
  if (static_cast<int>(cbs.size()) != s.C) throw std::runtime_error("ldpc_desegment: wrong code block count");

  tb.resize(static_cast<std::size_t>(B));
  if (s.C == 1) {
    for (int i = 0; i < B; ++i) tb[static_cast<std::size_t>(i)] = cbs[0][static_cast<std::size_t>(i)];
    return;
  }
  const int cbz = (B + s.C - 1) / s.C;
  std::size_t pos = 0;
  for (int c = 0; c < s.C; ++c) {
    const std::size_t take = static_cast<std::size_t>(cbz);
    for (std::size_t i = 0; i < take && pos < tb.size(); ++i)
      tb[pos++] = cbs[static_cast<std::size_t>(c)][i];
  }
}

}  // namespace phy::coding
