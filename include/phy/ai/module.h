// phy/ai/module.h
// M8 AI-PHY: common interface implemented by every learnable/inference block.
// A Module is deliberately unaware of the PHY frame structure: it only consumes and
// produces Tensors. This lets MLPs, task wrappers and future ONNX-backed modules
// share one load/forward/save contract.
#pragma once

#include <string>

#include "phy/ai/nn/tensor.h"

namespace phy::ai {

class Module {
 public:
  virtual ~Module() = default;

  // Human-readable module identifier, e.g. "Mlp" or "NeuralChannelEstimator".
  virtual std::string name() const = 0;

  // Inference: x -> y. Implementations must document their expected tensor shapes.
  virtual void forward(const Tensor& x, Tensor& y) const = 0;

  // Restore / persist parameters. Return true on success; false on unreadable or
  // malformed input (implementations must not throw for ordinary file errors).
  virtual bool load(const std::string& path) = 0;
  virtual bool save(const std::string& path) const = 0;
};

}  // namespace phy::ai
