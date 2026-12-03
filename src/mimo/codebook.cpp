#include "phy/mimo/codebook.h"

#include <cmath>
#include <stdexcept>

namespace phy::mimo {

namespace {

bool next_combination(std::vector<int>& c, int n) {
  const int k = static_cast<int>(c.size());
  if (k <= 0) return false;
  for (int i = k - 1; i >= 0; --i) {
    if (c[static_cast<std::size_t>(i)] < n - k + i) {
      ++c[static_cast<std::size_t>(i)];
      for (int j = i + 1; j < k; ++j)
        c[static_cast<std::size_t>(j)] = c[static_cast<std::size_t>(j - 1)] + 1;
      return true;
    }
  }
  return false;
}

void validate(int n_tx, int layers) {
  if (n_tx <= 0 || layers <= 0 || layers > n_tx)
    throw std::runtime_error("codebook: require 0 < layers <= n_tx");
}

}  // namespace

int codebook_size(int n_tx, int layers) {
  validate(n_tx, layers);
  long long n = 1;
  for (int i = 0; i < layers; ++i) n = n * (n_tx - i) / (i + 1);
  return static_cast<int>(n);
}

std::vector<int> codebook_columns(int n_tx, int layers, int pmi) {
  validate(n_tx, layers);
  if (pmi < 0 || pmi >= codebook_size(n_tx, layers)) throw std::runtime_error("codebook: PMI out of range");
  std::vector<int> c(static_cast<std::size_t>(layers));
  for (int i = 0; i < layers; ++i) c[static_cast<std::size_t>(i)] = i;
  for (int p = 0; p < pmi; ++p)
    if (!next_combination(c, n_tx)) throw std::runtime_error("codebook: PMI enumeration failed");
  return c;
}

CMatrix codebook_matrix(int n_tx, int layers, int pmi) {
  const std::vector<int> cols = codebook_columns(n_tx, layers, pmi);
  CMatrix w(n_tx, layers);
  const float scale = 1.f / std::sqrt(static_cast<float>(n_tx));
  for (int l = 0; l < layers; ++l) {
    const float q = static_cast<float>(cols[static_cast<std::size_t>(l)]);
    for (int p = 0; p < n_tx; ++p) {
      const float angle = 2.f * kPi * q * static_cast<float>(p) / static_cast<float>(n_tx);
      w.at(p, l) = scale * cf(std::cos(angle), std::sin(angle));
    }
  }
  return w;
}

}  // namespace phy::mimo
