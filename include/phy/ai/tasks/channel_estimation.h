// phy/ai/tasks/channel_estimation.h
// M8 AI-PHY: first concrete task -- neural channel estimation from pilot LS symbols.
// Tensor convention: complex vectors are flattened as interleaved [re0, im0, re1, im1, ...].
// The estimator maps 2*n_pilots floats (noisy LS estimates at evenly spaced pilots)
// to 2*n_subcarriers floats (the full-band channel response).
#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "phy/ai/module.h"
#include "phy/ai/nn/mlp.h"
#include "phy/ai/nn/tensor.h"
#include "phy/common/random.h"

namespace phy::ai::tasks {

// One synthetic training example: pilots = noisy LS input, full = target channel.
struct ChannelSample {
  Tensor pilots;  // shape {2 * num_pilots}
  Tensor full;    // shape {2 * num_subcarriers}
};

struct ChannelEstConfig {
  std::size_t num_subcarriers = 64;
  std::size_t num_pilots = 8;
  std::vector<std::size_t> hidden = {32, 24};  // hidden widths between input and output
};

class NeuralChannelEstimator : public Module {
 public:
  explicit NeuralChannelEstimator(ChannelEstConfig cfg = {});

  std::string name() const override { return "NeuralChannelEstimator"; }

  // Single sample: x {2*n_pilots} -> y {2*n_subcarriers}. Batches are also accepted
  // by the MLP layer ({n, 2*n_pilots} -> {n, 2*n_subcarriers}).
  void forward(const Tensor& x, Tensor& y) const override;

  // Friendly alias for forward, for callers that prefer task-oriented naming.
  void infer(const Tensor& pilot_ls, Tensor& h_full) const;

  // Generate a smooth fading channel (a few complex Fourier components plus a DC
  // term), sample it at uniformly spaced pilots, and add complex Gaussian noise.
  ChannelSample make_sample(float noise_std, phy::rnd::Rng& rng) const;
  std::vector<ChannelSample> make_dataset(std::size_t n, float noise_std, unsigned seed) const;

  // Train on freshly generated synthetic data. Returns the final MSE and stores
  // both the classical linear-interpolation baseline MSE and the trained MSE.
  float train(std::size_t epochs = 200, float lr = 0.01f, std::size_t batch_size = 32,
              float noise_std = 0.03f, std::size_t num_samples = 512, unsigned seed = 7u);

  float mse(const std::vector<ChannelSample>& samples) const;
  float mse(const Tensor& pilot_ls, const Tensor& true_h) const;

  float baseline_mse() const { return baseline_mse_; }
  float trained_mse() const { return trained_mse_; }
  const nn::Mlp& mlp() const { return mlp_; }

  bool load(const std::string& path) override;
  bool save(const std::string& path) const override;

 private:
  void linear_interpolate(const Tensor& pilots, Tensor& full) const;

  ChannelEstConfig cfg_;
  std::vector<std::size_t> pilot_sc_;  // subcarrier index of each pilot
  nn::Mlp mlp_;
  float baseline_mse_ = 0.f;
  float trained_mse_ = 0.f;
};

}  // namespace phy::ai::tasks
