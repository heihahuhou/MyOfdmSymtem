#include "phy/mimo/codebook.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace phy::mimo {

namespace {

void validate_typei(int n_tx, int layers) {
  if (n_tx != 1 && n_tx != 2 && n_tx != 4 && n_tx != 8)
    throw std::runtime_error("codebook: Type I supports 1/2/4/8 antenna ports");
  if (layers <= 0 || layers > std::min(4, n_tx))
    throw std::runtime_error("codebook: Type I supports 1-4 layers");
}

struct Ranges {
  int i1_1;
  int i1_2;
  int i1_3;
  int i2;
};

Ranges typei_ranges(int n_tx, int layers, TypeIPanelLayout layout) {
  validate_typei(n_tx, layers);
  if (n_tx == 1) return {1, 1, 1, 1};
  if (n_tx == 2) return layers == 1 ? Ranges{4, 1, 1, 1} : Ranges{2, 1, 1, 1};
  const TypeIPanelInfo p = typei_panel_info(n_tx, layout);
  const int n1o1 = p.n1 * p.o1;
  const int n2o2 = p.n2 * p.o2;
  if (layers == 1) return {n1o1, n2o2, 1, 4};
  if (layers == 2) {
    if (n_tx == 4) return {n1o1, n2o2, 2, 2};
    return {n1o1, n2o2, 4, 2};
  }
  // 3/4 layers.
  if (n_tx == 4) return {n1o1, n2o2, 1, 2};
  return {n1o1, n2o2, p.n1 == 4 ? 3 : 2, 2};
}

std::pair<int, int> k1_k2_2_layers(const TypeIPanelInfo& p, int i1_3) {
  if (p.n1 > p.n2 && p.n2 > 1) {
    if (i1_3 == 0) return {0, 0};
    if (i1_3 == 1) return {p.o1, 0};
    if (i1_3 == 2) return {0, p.o2};
    return {2 * p.o1, 0};
  }
  if (p.n1 == p.n2) {
    if (i1_3 == 0) return {0, 0};
    if (i1_3 == 1) return {p.o1, 0};
    if (i1_3 == 2) return {0, p.o2};
    return {p.o1, p.o2};
  }
  if (p.n1 == 2 && p.n2 == 1) {
    if (i1_3 == 0) return {0, 0};
    return {p.o1, 0};
  }
  // n1 > 2, n2 == 1.
  if (i1_3 == 0) return {0, 0};
  if (i1_3 == 1) return {p.o1, 0};
  if (i1_3 == 2) return {2 * p.o1, 0};
  return {3 * p.o1, 0};
}

std::pair<int, int> k1_k2_3_4_layers(const TypeIPanelInfo& p, int i1_3) {
  if (p.n1 == 2 && p.n2 == 1) return {p.o1, 0};
  if (p.n1 == 4 && p.n2 == 1) {
    if (i1_3 == 0) return {p.o1, 0};
    if (i1_3 == 1) return {2 * p.o1, 0};
    return {3 * p.o1, 0};
  }
  if (p.n1 == 2 && p.n2 == 2) {
    if (i1_3 == 0) return {p.o1, 0};
    if (i1_3 == 1) return {0, p.o2};
    return {p.o1, p.o2};
  }
  // 3x2 / 6x1 style panels: fall back to the horizontal offsets of Table 5.2.2.2.1-4.
  if (i1_3 == 0) return {p.o1, 0};
  if (i1_3 == 1) return {0, p.o2};
  if (i1_3 == 2) return {p.o1, p.o2};
  return {2 * p.o1, 0};
}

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

void validate_dft(int n_tx, int layers) {
  if (n_tx <= 0 || layers <= 0 || layers > n_tx)
    throw std::runtime_error("codebook: require 0 < layers <= n_tx");
}

}  // namespace

TypeIPanelInfo typei_panel_info(int n_tx, TypeIPanelLayout layout) {
  validate_typei(n_tx, 1);
  if (n_tx <= 2) return {1, 1, 1, 1};
  if (n_tx == 4) return {2, 1, 4, 1};
  if (layout == TypeIPanelLayout::kTwoByTwo) return {2, 2, 4, 4};
  return {4, 1, 4, 1};
}

int typei_codebook_size(int n_tx, int layers, TypeIPanelLayout layout) {
  const Ranges r = typei_ranges(n_tx, layers, layout);
  return r.i1_1 * r.i1_2 * r.i1_3 * r.i2;
}

TypeIIndices typei_decode_pmi(int n_tx, int layers, int pmi, TypeIPanelLayout layout) {
  const Ranges r = typei_ranges(n_tx, layers, layout);
  if (pmi < 0 || pmi >= typei_codebook_size(n_tx, layers, layout))
    throw std::runtime_error("codebook: PMI out of range");
  TypeIIndices idx;
  idx.i2 = pmi % r.i2;
  int t = pmi / r.i2;
  idx.i1_3 = t % r.i1_3;
  t /= r.i1_3;
  idx.i1_2 = t % r.i1_2;
  idx.i1_1 = t / r.i1_2;
  return idx;
}

CMatrix typei_codebook_matrix(int n_tx, int layers, int pmi, TypeIPanelLayout layout) {
  validate_typei(n_tx, layers);
  if (typei_codebook_size(n_tx, layers, layout) <= 0)
    throw std::runtime_error("codebook: empty Type I codebook");
  const TypeIIndices idx = typei_decode_pmi(n_tx, layers, pmi, layout);
  CMatrix w(n_tx, layers);

  if (n_tx == 1) {
    w.at(0, 0) = cf(1.f, 0.f);
    return w;
  }
  if (n_tx == 2) {
    if (layers == 1) {
      static const float re[4] = {1.f, 0.f, -1.f, 0.f};
      static const float im[4] = {0.f, 1.f, 0.f, -1.f};
      const float s = 1.f / std::sqrt(2.f);
      w.at(0, 0) = cf(s, 0.f);
      w.at(1, 0) = cf(s * re[pmi], s * im[pmi]);
    } else {
      const float a = 1.f / std::sqrt(2.f);
      if (pmi == 0) {
        w.at(0, 0) = cf(a, 0.f);
        w.at(1, 0) = cf(a, 0.f);
        w.at(0, 1) = cf(a, 0.f);
        w.at(1, 1) = cf(-a, 0.f);
      } else {
        w.at(0, 0) = cf(a, 0.f);
        w.at(1, 0) = cf(0.f, a);
        w.at(0, 1) = cf(a, 0.f);
        w.at(1, 1) = cf(0.f, -a);
      }
    }
    return w;
  }

  const TypeIPanelInfo p = typei_panel_info(n_tx, layout);
  const cf phi(std::cos(kPi * 0.5f * static_cast<float>(idx.i2)),
               std::sin(kPi * 0.5f * static_cast<float>(idx.i2)));
  int l[4] = {0, 0, 0, 0};
  int m[4] = {0, 0, 0, 0};
  cf pol[4] = {phi, phi, phi, phi};
  if (layers == 1) {
    l[0] = idx.i1_1;
    m[0] = idx.i1_2;
  } else {
    const std::pair<int, int> k = layers == 2 ? k1_k2_2_layers(p, idx.i1_3)
                                               : k1_k2_3_4_layers(p, idx.i1_3);
    if (layers == 2) {
      l[0] = idx.i1_1;
      m[0] = idx.i1_2;
      l[1] = idx.i1_1 + k.first;
      m[1] = idx.i1_2 + k.second;
      pol[1] = -phi;
    } else {
      l[0] = idx.i1_1;
      m[0] = idx.i1_2;
      l[1] = idx.i1_1 + k.first;
      m[1] = idx.i1_2 + k.second;
      l[2] = l[0];
      m[2] = m[0];
      l[3] = l[1];
      m[3] = m[1];
      pol[2] = -phi;
      pol[3] = -phi;
    }
  }

  const int half = n_tx / 2;
  // precode_symbol() already applies 1/sqrt(layers); keep W columns unit-norm here.
  const float scale = 1.f / std::sqrt(static_cast<float>(n_tx));
  for (int layer = 0; layer < layers; ++layer) {
    for (int port = 0; port < n_tx; ++port) {
      const int local = port % half;
      const int ih = local / p.n2;
      const int iv = local % p.n2;
      const float angle = 2.f * kPi *
                          (static_cast<float>(l[layer]) * static_cast<float>(ih) /
                               static_cast<float>(p.o1 * p.n1) +
                           static_cast<float>(m[layer]) * static_cast<float>(iv) /
                               static_cast<float>(p.o2 * p.n2));
      cf v(std::cos(angle), std::sin(angle));
      if (port >= half) v *= pol[layer];
      w.at(port, layer) = scale * v;
    }
  }
  return w;
}

int dft_codebook_size(int n_tx, int layers) {
  validate_dft(n_tx, layers);
  long long n = 1;
  for (int i = 0; i < layers; ++i) n = n * (n_tx - i) / (i + 1);
  return static_cast<int>(n);
}

std::vector<int> dft_codebook_columns(int n_tx, int layers, int pmi) {
  validate_dft(n_tx, layers);
  if (pmi < 0 || pmi >= dft_codebook_size(n_tx, layers))
    throw std::runtime_error("codebook: PMI out of range");
  std::vector<int> c(static_cast<std::size_t>(layers));
  for (int i = 0; i < layers; ++i) c[static_cast<std::size_t>(i)] = i;
  for (int p = 0; p < pmi; ++p)
    if (!next_combination(c, n_tx)) throw std::runtime_error("codebook: PMI enumeration failed");
  return c;
}

CMatrix dft_codebook_matrix(int n_tx, int layers, int pmi) {
  const std::vector<int> cols = dft_codebook_columns(n_tx, layers, pmi);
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
