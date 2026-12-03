// phy/mimo/matrix.h
// Minimal complex matrix primitives for M5. Deliberately header-only and dependency-free:
// the simulator uses tiny matrices (<= 8x8) where a straightforward Gauss-Jordan inverse is
// both fast enough and easier to audit than a third-party LAPACK binding.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "phy/common/types.h"

namespace phy::mimo {

struct CMatrix {
  int rows = 0;
  int cols = 0;
  std::vector<cf> data;

  CMatrix() = default;
  CMatrix(int r, int c, cf fill = cf(0.f, 0.f)) : rows(r), cols(c), data(static_cast<std::size_t>(r * c), fill) {}

  cf& at(int r, int c) { return data[static_cast<std::size_t>(r * cols + c)]; }
  const cf& at(int r, int c) const { return data[static_cast<std::size_t>(r * cols + c)]; }
  bool empty() const { return rows <= 0 || cols <= 0; }
};

inline CMatrix identity(int n) {
  CMatrix out(n, n);
  for (int i = 0; i < n; ++i) out.at(i, i) = cf(1.f, 0.f);
  return out;
}

inline CMatrix multiply(const CMatrix& a, const CMatrix& b) {
  if (a.cols != b.rows) return CMatrix();
  CMatrix out(a.rows, b.cols);
  for (int i = 0; i < a.rows; ++i) {
    for (int j = 0; j < b.cols; ++j) {
      cf s(0.f, 0.f);
      for (int k = 0; k < a.cols; ++k) s += a.at(i, k) * b.at(k, j);
      out.at(i, j) = s;
    }
  }
  return out;
}

inline CMatrix conj_transpose(const CMatrix& a) {
  CMatrix out(a.cols, a.rows);
  for (int i = 0; i < a.rows; ++i)
    for (int j = 0; j < a.cols; ++j) out.at(j, i) = std::conj(a.at(i, j));
  return out;
}

inline CMatrix scaled(const CMatrix& a, float s) {
  CMatrix out = a;
  for (auto& v : out.data) v *= s;
  return out;
}

inline cvec mat_vec(const CMatrix& a, const cvec& v) {
  if (a.cols != static_cast<int>(v.size())) return cvec();
  cvec out(static_cast<std::size_t>(a.rows), cf(0.f, 0.f));
  for (int i = 0; i < a.rows; ++i)
    for (int j = 0; j < a.cols; ++j) out[static_cast<std::size_t>(i)] += a.at(i, j) * v[static_cast<std::size_t>(j)];
  return out;
}

inline CMatrix add_scaled_identity(const CMatrix& a, float s) {
  CMatrix out = a;
  for (int i = 0; i < std::min(out.rows, out.cols); ++i) out.at(i, i) += cf(s, 0.f);
  return out;
}

inline float norm_fro_sq(const CMatrix& a) {
  float s = 0.f;
  for (const auto& v : a.data) s += std::norm(v);
  return s;
}

// Gauss-Jordan with partial pivoting. Returns false for non-square or singular inputs.
inline bool inverse(const CMatrix& a, CMatrix& out) {
  if (a.rows <= 0 || a.rows != a.cols) return false;
  const int n = a.rows;
  CMatrix aug(n, 2 * n);
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) {
      aug.at(i, j) = a.at(i, j);
      aug.at(i, n + j) = (i == j) ? cf(1.f, 0.f) : cf(0.f, 0.f);
    }
  }
  for (int col = 0; col < n; ++col) {
    int pivot = col;
    float best = std::norm(aug.at(col, col));
    for (int r = col + 1; r < n; ++r) {
      const float mag = std::norm(aug.at(r, col));
      if (mag > best) {
        best = mag;
        pivot = r;
      }
    }
    if (best < 1e-12f) return false;
    if (pivot != col) {
      for (int c = 0; c < 2 * n; ++c) std::swap(aug.at(col, c), aug.at(pivot, c));
    }
    const cf inv = 1.f / aug.at(col, col);
    for (int c = 0; c < 2 * n; ++c) aug.at(col, c) *= inv;
    for (int r = 0; r < n; ++r) {
      if (r == col) continue;
      const cf factor = aug.at(r, col);
      if (std::norm(factor) < 1e-20f) continue;
      for (int c = 0; c < 2 * n; ++c) aug.at(r, c) -= factor * aug.at(col, c);
    }
  }
  out = CMatrix(n, n);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) out.at(i, j) = aug.at(i, n + j);
  return true;
}

// Complex determinant via Gaussian elimination (used for MIMO capacity log-det).
inline cf determinant(const CMatrix& a) {
  if (a.rows <= 0 || a.rows != a.cols) return cf(0.f, 0.f);
  CMatrix m = a;
  const int n = m.rows;
  cf det(1.f, 0.f);
  for (int col = 0; col < n; ++col) {
    int pivot = col;
    float best = std::norm(m.at(col, col));
    for (int r = col + 1; r < n; ++r) {
      const float mag = std::norm(m.at(r, col));
      if (mag > best) {
        best = mag;
        pivot = r;
      }
    }
    if (best < 1e-12f) return cf(0.f, 0.f);
    if (pivot != col) {
      for (int c = 0; c < n; ++c) std::swap(m.at(col, c), m.at(pivot, c));
      det = -det;
    }
    det *= m.at(col, col);
    for (int r = col + 1; r < n; ++r) {
      const cf factor = m.at(r, col) / m.at(col, col);
      for (int c = col; c < n; ++c) m.at(r, c) -= factor * m.at(col, c);
    }
  }
  return det;
}

}  // namespace phy::mimo
