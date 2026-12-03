// phy/mimo/layer_mapping.h
// Layer -> antenna-port precoding for M5 spatial multiplexing.
#pragma once

#include "phy/common/types.h"
#include "phy/mimo/matrix.h"

namespace phy::mimo {

// W is n_tx x layers. Each layer symbol has unit average power; dividing by sqrt(layers)
// keeps the total transmit power across ports equal to one symbol, independent of rank.
void precode_symbol(const cvec& layers, const CMatrix& W, cvec& ports);

// Convenience wrapper.
cvec precode_symbol(const cvec& layers, const CMatrix& W);

}  // namespace phy::mimo
