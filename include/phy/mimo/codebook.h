// phy/mimo/codebook.h
// M5 baseline precoder codebook: orthonormal DFT columns with deterministic PMI enumeration.
// This is a compact simulation codebook, NOT the full 38.214 Type I single-panel table.
#pragma once

#include <vector>

#include "phy/mimo/matrix.h"

namespace phy::mimo {

// Number of usable PMIs for n_tx transmit ports and `layers` layers.
int codebook_size(int n_tx, int layers);

// Columns selected by PMI (each in [0, n_tx)). Throws on invalid arguments.
std::vector<int> codebook_columns(int n_tx, int layers, int pmi);

// n_tx x layers precoder with unit-norm, mutually orthogonal columns.
CMatrix codebook_matrix(int n_tx, int layers, int pmi);

}  // namespace phy::mimo
