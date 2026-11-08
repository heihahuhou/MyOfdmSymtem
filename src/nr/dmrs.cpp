// phy/nr/dmrs.cpp
#include "phy/nr/dmrs.h"

#include <stdexcept>

#include "phy/nr/sequence.h"

namespace phy::nr {

void pdsch_dmrs_type1(const DmrsConfig& cfg, int slot, int n_sc, cvec& pilots_even) {
  if ((n_sc & 1) != 0) throw std::runtime_error("pdsch_dmrs_type1: n_sc must be even");
  const std::size_t m_len = static_cast<std::size_t>(n_sc) / 2;

  const std::uint32_t c_init = ((1u << 17) * static_cast<std::uint32_t>(14 * slot + cfg.l0 + 1) *
                                    static_cast<std::uint32_t>(2 * cfg.n_id + 1) +
                                2u * static_cast<std::uint32_t>(cfg.n_id) + static_cast<std::uint32_t>(cfg.n_scid)) &
                               ((1u << 31) - 1u);

  GoldSequence g(c_init);
  const float kInvSqrt2 = 1.f / std::sqrt(2.f);
  pilots_even.resize(m_len);
  for (std::size_t m = 0; m < m_len; ++m) {
    const float b0 = 1.f - 2.f * static_cast<float>(g.next());
    const float b1 = 1.f - 2.f * static_cast<float>(g.next());
    pilots_even[m] = cf(kInvSqrt2 * b0, kInvSqrt2 * b1);
  }
}

}  // namespace phy::nr
