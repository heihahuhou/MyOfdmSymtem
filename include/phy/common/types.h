// phy/common/types.h
// Basic type definitions: the single source of truth for all complex/bit/real containers in this platform.
// Design constraint: no third-party linear algebra library; use std::vector as the sequence container for now;
// the container allocator can later be swapped for an Eigen/MKL aligned allocator (see docs/01_ARCHITECTURE.md).
#pragma once

#include <complex>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace phy {

using cf = std::complex<float>;   // Single-precision complex (primary simulation data type)
using cd = std::complex<double>;  // Double-precision complex (numeric reference / offline computation)
using cvec = std::vector<cf>;
using dvec = std::vector<cd>;
using fvec = std::vector<float>;
using bvec = std::vector<std::uint8_t>;  // Bit buffer, 1 bit / 1 byte (easier debugging; hot paths may later use bit packing)

constexpr float kPi = 3.14159265358979323846f;
constexpr double kPiD = 3.14159265358979323846;

}  // namespace phy
