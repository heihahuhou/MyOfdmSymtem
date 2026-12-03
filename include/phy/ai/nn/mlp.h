// phy/ai/nn/mlp.h
// M8 AI-PHY: dependency-free multilayer perceptron (Dense + ReLU, last layer linear).
// The implementation is intentionally tiny: Xavier-like deterministic initialization,
// a mini-batch SGD trainer for demos, and a human-readable text serialization format.
// No BLAS, no autodiff engine, no third-party headers.
#pragma once

#include <cstddef>
#include <initializer_list>
#include <iosfwd>
#include <string>
#include <vector>

#include "phy/ai/module.h"
#include "phy/ai/nn/tensor.h"

namespace phy::ai::nn {

// One fully connected layer. Weights are row-major: w[o * in + i].
struct Dense {
  std::size_t in = 0;
  std::size_t out = 0;
  bool relu = true;            // false only for the network's last layer
  std::vector<float> w;        // [out * in]
  std::vector<float> b;        // [out]
};

struct FitOptions {
  std::size_t epochs = 120;
  float lr = 0.01f;
  std::size_t batch_size = 32;
  unsigned seed = 1u;          // deterministic shuffle during SGD
};

class Mlp : public Module {
 public:
  // widths = {input, hidden..., output}; e.g. {16, 32, 24, 128}.
  explicit Mlp(std::initializer_list<std::size_t> widths);
  explicit Mlp(const std::vector<std::size_t>& widths);

  std::string name() const override { return "Mlp"; }

  // forward accepts shape {in} (one sample) or {n, in} (a batch) and produces
  // shape {out} or {n, out} respectively.
  void forward(const Tensor& x, Tensor& y) const override;

  // Mini-batch SGD on a batch of samples: x {n, in}, target {n, out}.
  // Returns the final mean squared error over the whole supplied dataset.
  float fit(const Tensor& x, const Tensor& target, const FitOptions& opt = {});

  // Mean squared error of predictions versus target (same shapes as fit).
  float mse(const Tensor& x, const Tensor& target) const;

  bool load(const std::string& path) override;
  bool save(const std::string& path) const override;

  // Stream overloads let task wrappers embed an MLP inside their own file format.
  bool load(std::istream& is);
  bool save(std::ostream& os) const;

  std::size_t input_size() const;
  std::size_t output_size() const;
  const std::vector<Dense>& layers() const { return layers_; }

 private:
  void init_weights();  // deterministic, seeded by layer dimensions
  void forward_batch(const float* x, std::size_t n, float* y) const;

  std::vector<Dense> layers_;
};

}  // namespace phy::ai::nn
