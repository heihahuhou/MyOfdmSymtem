#include "phy/mimo/layer_mapping.h"

#include <cmath>
#include <stdexcept>

namespace phy::mimo {

void precode_symbol(const cvec& layers, const CMatrix& W, cvec& ports) {
  if (W.rows <= 0 || W.cols != static_cast<int>(layers.size()))
    throw std::runtime_error("precode_symbol: precoder/layer dimension mismatch");
  ports.assign(static_cast<std::size_t>(W.rows), cf(0.f, 0.f));
  const float scale = 1.f / std::sqrt(static_cast<float>(W.cols));
  for (int p = 0; p < W.rows; ++p) {
    cf s(0.f, 0.f);
    for (int l = 0; l < W.cols; ++l) s += W.at(p, l) * layers[static_cast<std::size_t>(l)];
    ports[static_cast<std::size_t>(p)] = scale * s;
  }
}

cvec precode_symbol(const cvec& layers, const CMatrix& W) {
  cvec out;
  precode_symbol(layers, W, out);
  return out;
}

}  // namespace phy::mimo
