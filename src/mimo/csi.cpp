#include "phy/mimo/csi.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "phy/mimo/codebook.h"
#include "phy/mimo/layer_mapping.h"

namespace phy::mimo {

CMatrix effective_channel(const CMatrix& H, const CMatrix& W) {
  if (H.empty() || W.empty() || H.cols != W.rows) return CMatrix();
  return multiply(H, W);
}

CsiReport select_csi(const CMatrix& H, int max_layers, float noise_var, int n_tx) {
  if (H.empty() || H.cols != n_tx || noise_var <= 0.f)
    throw std::runtime_error("select_csi: invalid channel/noise arguments");
  const int n_rx = H.rows;
  const int layers_max = std::min({max_layers, n_rx, n_tx});
  if (layers_max < 1) throw std::runtime_error("select_csi: no usable layer");

  CsiReport best;
  best.capacity_bps_hz = -1.f;
  const float inv_noise = 1.f / noise_var;

  for (int layers = 1; layers <= layers_max; ++layers) {
    const int n_pmi = codebook_size(n_tx, layers);
    for (int pmi = 0; pmi < n_pmi; ++pmi) {
      const CMatrix W = codebook_matrix(n_tx, layers, pmi);
      const CMatrix Heff = effective_channel(H, W);
      const CMatrix gram = multiply(conj_transpose(Heff), Heff);
      const CMatrix m = scaled(add_scaled_identity(gram, inv_noise), inv_noise);
      const cf det = determinant(m);
      if (det.real() <= 0.f) continue;
      const float capacity = static_cast<float>(std::log2(static_cast<double>(det.real())));
      // Prefer lower rank on (numerical) ties; it is more robust to CSI error.
      if (capacity > best.capacity_bps_hz + 1e-4f ||
          (std::fabs(capacity - best.capacity_bps_hz) <= 1e-4f && layers < best.ri)) {
        best.ri = layers;
        best.pmi = pmi;
        best.cqi = cqi_from_spectral_efficiency(capacity / static_cast<double>(layers));
        best.capacity_bps_hz = capacity;
        best.sinr_db = static_cast<float>(
            10.0 * std::log10(std::max(1e-6, std::exp2(static_cast<double>(capacity) / layers) - 1.0)));
        best.W = W;
      }
    }
  }
  if (best.capacity_bps_hz < 0.f) best.capacity_bps_hz = 0.f;  // zero-channel fallback
  return best;
}

}  // namespace phy::mimo
