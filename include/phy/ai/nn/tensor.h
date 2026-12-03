// phy/ai/nn/tensor.h
// M8 AI-PHY: minimal tensor container for the in-process inference engine.
// Design goal: zero third-party dependencies, row-major std::vector<float> storage
// and a shape vector. It is deliberately small -- enough for MLP inference/training
// and for exchanging data with the rest of the PHY simulator.
// Complex PHY signals are represented as interleaved real/imaginary floats
// (e.g. [re0, im0, re1, im1, ...]) so no std::complex leaks into the AI layer.
#pragma once

#include <cstddef>
#include <initializer_list>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace phy::ai {

// A row-major N-dimensional float tensor.
// Notable behaviour of reshape(): the element count may change; existing data are
// preserved in prefix order and newly exposed slots are zero-filled. This keeps the
// class convenient as a data-exchange buffer while still supporting strict shape
// changes where the element count is unchanged.
class Tensor {
 public:
  Tensor() = default;
  explicit Tensor(std::vector<std::size_t> shape) : shape_(std::move(shape)) {
    data_.resize(element_count(shape_), 0.f);
  }
  Tensor(std::vector<std::size_t> shape, std::vector<float> data)
      : shape_(std::move(shape)), data_(std::move(data)) {
    if (data_.size() != element_count(shape_)) {
      throw std::runtime_error("Tensor: data size does not match shape");
    }
  }
  Tensor(std::initializer_list<std::size_t> shape) : Tensor(std::vector<std::size_t>(shape)) {}

  static std::size_t element_count(const std::vector<std::size_t>& shape) {
    std::size_t n = 1;
    for (const std::size_t d : shape) n *= d;
    return shape.empty() ? 0 : n;
  }

  // Change shape; prefix data are preserved, new slots are zero-filled.
  Tensor& reshape(std::vector<std::size_t> shape) {
    const std::size_t n = element_count(shape);
    data_.resize(n, 0.f);
    shape_ = std::move(shape);
    return *this;
  }
  Tensor& reshape(std::initializer_list<std::size_t> shape) {
    return reshape(std::vector<std::size_t>(shape));
  }

  // Bounds-checked element access, both linear and multi-dimensional.
  float& at(std::size_t linear) {
    if (linear >= data_.size()) throw std::out_of_range("Tensor::at: linear index out of range");
    return data_[linear];
  }
  const float& at(std::size_t linear) const {
    if (linear >= data_.size()) throw std::out_of_range("Tensor::at: linear index out of range");
    return data_[linear];
  }
  float& at(std::initializer_list<std::size_t> indices) { return at(index_of(indices)); }
  const float& at(std::initializer_list<std::size_t> indices) const { return at(index_of(indices)); }

  float& operator[](std::size_t linear) { return data_[linear]; }
  const float& operator[](std::size_t linear) const { return data_[linear]; }

  const std::vector<std::size_t>& shape() const { return shape_; }
  std::size_t size() const { return data_.size(); }
  bool empty() const { return data_.empty(); }
  std::vector<float>& data() { return data_; }
  const std::vector<float>& data() const { return data_; }
  float* data_ptr() { return data_.data(); }
  const float* data_ptr() const { return data_.data(); }

  // Debug helper, e.g. "Tensor([2,3])=[...]".
  std::string to_string() const {
    std::string s = "Tensor([";
    for (std::size_t k = 0; k < shape_.size(); ++k) {
      if (k) s += ",";
      s += std::to_string(shape_[k]);
    }
    s += "])=[";
    for (std::size_t k = 0; k < data_.size(); ++k) {
      if (k) s += ",";
      s += std::to_string(data_[k]);
    }
    s += "]";
    return s;
  }

 private:
  std::size_t index_of(std::initializer_list<std::size_t> indices) const {
    if (indices.size() != shape_.size()) {
      throw std::runtime_error("Tensor::at: index rank does not match shape");
    }
    std::size_t linear = 0;
    std::size_t k = 0;
    for (const std::size_t i : indices) {
      if (i >= shape_[k]) throw std::out_of_range("Tensor::at: index out of range");
      linear = linear * shape_[k] + i;
      ++k;
    }
    return linear;
  }

  std::vector<std::size_t> shape_;
  std::vector<float> data_;
};

}  // namespace phy::ai

namespace phy::ai::nn {

// Convenience alias: both phy::ai::Tensor and phy::ai::nn::Tensor name the same type.
using Tensor = phy::ai::Tensor;

}  // namespace phy::ai::nn
