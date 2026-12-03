// phy/ai/tasks/channel_estimation.cpp
#include "phy/ai/tasks/channel_estimation.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <utility>

namespace phy::ai::tasks {
namespace {

constexpr int kFourierComponents = 3;  // smooth frequency-selective fading

std::vector<std::size_t> mlp_widths(const ChannelEstConfig& cfg) {
  std::vector<std::size_t> widths;
  widths.reserve(cfg.hidden.size() + 2);
  widths.push_back(2 * cfg.num_pilots);
  widths.insert(widths.end(), cfg.hidden.begin(), cfg.hidden.end());
  widths.push_back(2 * cfg.num_subcarriers);
  return widths;
}

}  // namespace

NeuralChannelEstimator::NeuralChannelEstimator(ChannelEstConfig cfg)
    : cfg_(std::move(cfg)), mlp_(mlp_widths(cfg_)) {
  if (cfg_.num_subcarriers == 0 || cfg_.num_pilots < 2 || cfg_.num_pilots > cfg_.num_subcarriers) {
    throw std::runtime_error("NeuralChannelEstimator: invalid subcarrier/pilot counts");
  }
  pilot_sc_.resize(cfg_.num_pilots);
  for (std::size_t p = 0; p < cfg_.num_pilots; ++p) {
    pilot_sc_[p] = p * cfg_.num_subcarriers / cfg_.num_pilots;
  }

}

void NeuralChannelEstimator::forward(const Tensor& x, Tensor& y) const {
  const std::size_t expected = 2 * cfg_.num_pilots;
  const bool single = x.shape().size() == 1 && x.shape()[0] == expected;
  const bool batch = x.shape().size() == 2 && x.shape()[1] == expected;
  if (!single && !batch) {
    throw std::runtime_error("NeuralChannelEstimator::forward: unexpected pilot tensor shape");
  }
  mlp_.forward(x, y);
}

void NeuralChannelEstimator::infer(const Tensor& pilot_ls, Tensor& h_full) const {
  forward(pilot_ls, h_full);
}

ChannelSample NeuralChannelEstimator::make_sample(float noise_std, phy::rnd::Rng& rng) const {
  const std::size_t nsc = cfg_.num_subcarriers;

  // H[k] = 1 + sum_m a_m * exp(j(2*pi*f_m*k/N + phi_m)), with small integer-ish
  // frequencies. The response is smooth in frequency, so pilot interpolation is
  // possible but imperfect -- exactly the bias/noise tradeoff a small MLP can learn.
  float amp[kFourierComponents];
  float freq[kFourierComponents];
  float phase[kFourierComponents];
  for (int m = 0; m < kFourierComponents; ++m) {
    amp[m] = 0.08f + 0.22f * rng.uniform();
    freq[m] = 1.f + 3.f * rng.uniform();
    phase[m] = 2.f * kPi * rng.uniform();
  }

  cvec h(nsc);
  for (std::size_t k = 0; k < nsc; ++k) {
    cf value(1.f, 0.f);
    for (int m = 0; m < kFourierComponents; ++m) {
      const float theta = 2.f * kPi * freq[m] * static_cast<float>(k) / static_cast<float>(nsc) + phase[m];
      value += amp[m] * cf(std::cos(theta), std::sin(theta));
    }
    h[k] = value;
  }

  Tensor pilots({2 * cfg_.num_pilots});
  const float sigma = noise_std / std::sqrt(2.f);  // split CN(0, noise_std^2) across re/im
  for (std::size_t p = 0; p < cfg_.num_pilots; ++p) {
    const cf noisy = h[pilot_sc_[p]] + cf(rng.gauss() * sigma, rng.gauss() * sigma);
    pilots[2 * p] = noisy.real();
    pilots[2 * p + 1] = noisy.imag();
  }

  Tensor full({2 * nsc});
  for (std::size_t k = 0; k < nsc; ++k) {
    full[2 * k] = h[k].real();
    full[2 * k + 1] = h[k].imag();
  }
  return ChannelSample{pilots, full};
}

std::vector<ChannelSample> NeuralChannelEstimator::make_dataset(std::size_t n, float noise_std,
                                                                unsigned seed) const {
  phy::rnd::Rng rng(seed);
  std::vector<ChannelSample> data;
  data.reserve(n);
  for (std::size_t i = 0; i < n; ++i) data.push_back(make_sample(noise_std, rng));
  return data;
}

void NeuralChannelEstimator::linear_interpolate(const Tensor& pilots, Tensor& full) const {
  const std::size_t nsc = cfg_.num_subcarriers;
  const std::size_t np = cfg_.num_pilots;
  if (pilots.size() != 2 * np) {
    throw std::runtime_error("NeuralChannelEstimator::linear_interpolate: bad pilot size");
  }
  full.reshape({2 * nsc});
  for (std::size_t k = 0; k < nsc; ++k) {
    std::size_t p = 0;
    while (p + 1 < np && pilot_sc_[p + 1] <= k) ++p;
    cf value;
    if (p + 1 >= np) {
      value = cf(pilots[2 * p], pilots[2 * p + 1]);
    } else {
      const float t = static_cast<float>(k - pilot_sc_[p]) /
                      static_cast<float>(pilot_sc_[p + 1] - pilot_sc_[p]);
      const cf left(pilots[2 * p], pilots[2 * p + 1]);
      const cf right(pilots[2 * (p + 1)], pilots[2 * (p + 1) + 1]);
      value = left * (1.f - t) + right * t;
    }
    full[2 * k] = value.real();
    full[2 * k + 1] = value.imag();
  }
}

float NeuralChannelEstimator::mse(const Tensor& pilot_ls, const Tensor& true_h) const {
  if (true_h.size() != 2 * cfg_.num_subcarriers) {
    throw std::runtime_error("NeuralChannelEstimator::mse: bad target size");
  }
  Tensor est;
  forward(pilot_ls, est);
  double acc = 0.0;
  for (std::size_t i = 0; i < est.size(); ++i) {
    const double e = static_cast<double>(est[i]) - true_h[i];
    acc += e * e;
  }
  return static_cast<float>(acc / static_cast<double>(est.size()));
}

float NeuralChannelEstimator::mse(const std::vector<ChannelSample>& samples) const {
  if (samples.empty()) return 0.f;
  double acc = 0.0;
  for (const ChannelSample& s : samples) acc += mse(s.pilots, s.full);
  return static_cast<float>(acc / static_cast<double>(samples.size()));
}

float NeuralChannelEstimator::train(std::size_t epochs, float lr, std::size_t batch_size,
                                   float noise_std, std::size_t num_samples, unsigned seed) {
  const std::vector<ChannelSample> data = make_dataset(num_samples, noise_std, seed);
  if (data.empty()) throw std::runtime_error("NeuralChannelEstimator::train: empty dataset");

  // Classical reference: linear interpolation of the noisy pilots.
  double base = 0.0;
  Tensor interp;
  for (const ChannelSample& s : data) {
    linear_interpolate(s.pilots, interp);
    for (std::size_t i = 0; i < interp.size(); ++i) {
      const double e = static_cast<double>(interp[i]) - s.full[i];
      base += e * e;
    }
  }
  baseline_mse_ = static_cast<float>(base / static_cast<double>(data.size() * interp.size()));

  // Pack the dataset into row-major tensors expected by nn::Mlp::fit.
  Tensor x({data.size(), 2 * cfg_.num_pilots});
  Tensor target({data.size(), 2 * cfg_.num_subcarriers});
  for (std::size_t i = 0; i < data.size(); ++i) {
    std::copy(data[i].pilots.data().begin(), data[i].pilots.data().end(),
              x.data().begin() + static_cast<std::ptrdiff_t>(i * data[i].pilots.size()));
    std::copy(data[i].full.data().begin(), data[i].full.data().end(),
              target.data().begin() + static_cast<std::ptrdiff_t>(i * data[i].full.size()));
  }

  nn::FitOptions opt;
  opt.epochs = epochs;
  opt.lr = lr;
  opt.batch_size = batch_size;
  opt.seed = seed;
  trained_mse_ = mlp_.fit(x, target, opt);
  return trained_mse_;
}

bool NeuralChannelEstimator::save(const std::string& path) const {
  std::ofstream os(path);
  if (!os) return false;
  os << "CHANNEL_EST_V1\n";
  os << cfg_.num_subcarriers << " " << cfg_.num_pilots << "\n";
  return mlp_.save(os);
}

bool NeuralChannelEstimator::load(const std::string& path) {
  std::ifstream is(path);
  if (!is) return false;
  std::string magic;
  std::size_t nsc = 0;
  std::size_t np = 0;
  if (!(is >> magic) || magic != "CHANNEL_EST_V1") return false;
  if (!(is >> nsc >> np)) return false;
  if (nsc != cfg_.num_subcarriers || np != cfg_.num_pilots) return false;
  return mlp_.load(is);
}

}  // namespace phy::ai::tasks
