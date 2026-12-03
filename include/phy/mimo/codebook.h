// phy/mimo/codebook.h
// 3GPP TS 38.214 5.2.2.2.1 Type I single-panel, dual-polarized codebook (codebookMode 1).
// Supports 1/2/4/8 CSI-RS ports and 1-4 layers. For 8 ports the default panel is 4x1
// (N1=4, N2=1, O1=O2=4); the 2x2 panel is available explicitly.
//
// The legacy DFT baseline used by the first M5 prototype is retained as `dft_*` for
// A/B comparisons; the default `codebook_*` API now uses the 38.214 Type I table.
#pragma once

#include <vector>

#include "phy/mimo/matrix.h"

namespace phy::mimo {

enum class TypeIPanelLayout { kAuto, kFourByOne, kTwoByTwo };

struct TypeIPanelInfo {
  int n1 = 0;
  int n2 = 0;
  int o1 = 0;
  int o2 = 0;
};

struct TypeIIndices {
  int i1_1 = 0;
  int i1_2 = 0;
  int i1_3 = 0;
  int i2 = 0;
};

// Panel geometry for n_tx ports. n_tx=2 uses the special 2-port table, n_tx=4 uses 2x1,
// n_tx=8 uses 4x1 unless kTwoByTwo is requested.
TypeIPanelInfo typei_panel_info(int n_tx, TypeIPanelLayout layout = TypeIPanelLayout::kAuto);

// Number of PMIs and decoding of a flat PMI index into (i_1_1, i_1_2, i_1_3, i_2).
int typei_codebook_size(int n_tx, int layers, TypeIPanelLayout layout = TypeIPanelLayout::kAuto);
TypeIIndices typei_decode_pmi(int n_tx, int layers, int pmi,
                              TypeIPanelLayout layout = TypeIPanelLayout::kAuto);

// n_tx x layers precoder with total transmit power normalized to one.
CMatrix typei_codebook_matrix(int n_tx, int layers, int pmi,
                              TypeIPanelLayout layout = TypeIPanelLayout::kAuto);

// Legacy DFT baseline (compact simulation codebook, not a 3GPP table).
int dft_codebook_size(int n_tx, int layers);
std::vector<int> dft_codebook_columns(int n_tx, int layers, int pmi);
CMatrix dft_codebook_matrix(int n_tx, int layers, int pmi);

// Default codebook API used by CSI feedback and the MIMO link: Type I.
inline int codebook_size(int n_tx, int layers) { return typei_codebook_size(n_tx, layers); }
inline CMatrix codebook_matrix(int n_tx, int layers, int pmi) { return typei_codebook_matrix(n_tx, layers, pmi); }
inline std::vector<int> codebook_columns(int n_tx, int layers, int pmi) {
  return dft_codebook_columns(n_tx, layers, pmi);
}

}  // namespace phy::mimo
