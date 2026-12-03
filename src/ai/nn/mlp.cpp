// phy/ai/nn/mlp.cpp
#include "phy/ai/nn/mlp.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <istream>
#include <ostream>
#include <stdexcept>
#include <utility>

namespace phy::ai::nn {
namespace {

// Tiny deterministic PRNG (LCG) used for weight initialization and batch shuffling.
std::uint32_t next_u32(std::uint32_t& state) {
  state = state * 1664525u + 1013904223u;
  return state;
}

float next_uniform01(std::uint32_t& state) {
  return static_cast<float>(next_u32(state) >> 8) / 16777216.0f;
}

std::size_t sample_count(const Tensor& x, std::size_t in_dim) {
  if (x.shape().size() == 1 && x.shape()[0] == in_dim) return 1;
  if (x.shape().size() == 2 && x.shape()[1] == in_dim) return x.shape()[0];
  throw std::runtime_error("Mlp: unexpected tensor shape (expected {in} or {n, in})");
}

}  // namespace

Mlp::Mlp(std::initializer_list<std::size_t> widths) : Mlp(std::vector<std::size_t>(widths)) {}

Mlp::Mlp(const std::vector<std::size_t>& widths) {
  if (widths.size() < 2) {
    throw std::runtime_error("Mlp: widths must contain at least input and output sizes");
  }
  layers_.reserve(widths.size() - 1);
  for (std::size_t i = 0; i + 1 < widths.size(); ++i) {
    Dense d;
    d.in = widths[i];
    d.out = widths[i + 1];
    d.relu = (i + 2 < widths.size());  // last layer stays linear
    if (d.in == 0 || d.out == 0) throw std::runtime_error("Mlp: zero layer dimension");
    d.w.resize(d.in * d.out);
    d.b.assign(d.out, 0.f);
    layers_.push_back(std::move(d));
  }
  init_weights();
}

void Mlp::init_weights() {
  std::uint32_t state = 0x9E3779B9u;
  for (std::size_t l = 0; l < layers_.size(); ++l) {
    Dense& d = layers_[l];
    state ^= static_cast<std::uint32_t>(d.in * 131u + d.out * 17u + l + 1u);
    const float limit = std::sqrt(6.f / static_cast<float>(d.in + d.out));
    for (float& w : d.w) w = (2.f * next_uniform01(state) - 1.f) * limit;
    // Biases remain zero.
  }
}

std::size_t Mlp::input_size() const { return layers_.empty() ? 0 : layers_.front().in; }
std::size_t Mlp::output_size() const { return layers_.empty() ? 0 : layers_.back().out; }

void Mlp::forward_batch(const float* x, std::size_t n, float* y) const {
  std::vector<float> act(x, x + n * input_size());
  for (const Dense& d : layers_) {
    std::vector<float> next(n * d.out);
    for (std::size_t s = 0; s < n; ++s) {
      const float* in = &act[s * d.in];
      float* out = &next[s * d.out];
      for (std::size_t o = 0; o < d.out; ++o) {
        const float* w = &d.w[o * d.in];
        float v = d.b[o];
        for (std::size_t i = 0; i < d.in; ++i) v += w[i] * in[i];
        out[o] = d.relu ? (v > 0.f ? v : 0.f) : v;
      }
    }
    act.swap(next);
  }
  std::copy(act.begin(), act.end(), y);
}

void Mlp::forward(const Tensor& x, Tensor& y) const {
  const std::size_t n = sample_count(x, input_size());
  std::vector<float> result(n * output_size());
  forward_batch(x.data_ptr(), n, result.data());
  if (n == 1) {
    y.reshape({output_size()});
  } else {
    y.reshape({n, output_size()});
  }
  std::copy(result.begin(), result.end(), y.data().begin());
}

float Mlp::mse(const Tensor& x, const Tensor& target) const {
  const std::size_t n = sample_count(x, input_size());
  if (target.size() != n * output_size()) {
    throw std::runtime_error("Mlp::mse: target size mismatch");
  }
  std::vector<float> result(n * output_size());
  forward_batch(x.data_ptr(), n, result.data());
  double acc = 0.0;
  for (std::size_t i = 0; i < result.size(); ++i) {
    const double e = static_cast<double>(result[i]) - target[i];
    acc += e * e;
  }
  return static_cast<float>(acc / static_cast<double>(result.size()));
}

float Mlp::fit(const Tensor& x, const Tensor& target, const FitOptions& opt) {
  const std::size_t n = sample_count(x, input_size());
  if (n == 0 || target.size() != n * output_size()) {
    throw std::runtime_error("Mlp::fit: target size mismatch or empty dataset");
  }
  const std::size_t in_dim = input_size();
  const std::size_t out_dim = output_size();
  const std::size_t batch = std::max<std::size_t>(1, opt.batch_size);
  std::vector<std::size_t> order(n);
  for (std::size_t i = 0; i < n; ++i) order[i] = i;
  std::uint32_t rng_state = opt.seed == 0u ? 1u : opt.seed;

  for (std::size_t epoch = 0; epoch < opt.epochs; ++epoch) {
    for (std::size_t i = n; i > 1; --i) {
      std::swap(order[i - 1], order[next_u32(rng_state) % i]);
    }
    for (std::size_t start = 0; start < n; start += batch) {
      const std::size_t b = std::min(batch, n - start);

      // Gather this mini-batch into contiguous buffers.
      std::vector<float> xb(b * in_dim), tb(b * out_dim);
      for (std::size_t j = 0; j < b; ++j) {
        const std::size_t src = order[start + j];
        std::copy_n(&x[src * in_dim], in_dim, &xb[j * in_dim]);
        std::copy_n(&target[src * out_dim], out_dim, &tb[j * out_dim]);
      }

      // Forward pass, keeping every layer's pre-activation and activation.
      std::vector<std::vector<float>> act(layers_.size() + 1), pre(layers_.size());
      act[0] = xb;
      for (std::size_t l = 0; l < layers_.size(); ++l) {
        const Dense& d = layers_[l];
        pre[l].assign(b * d.out, 0.f);
        act[l + 1].assign(b * d.out, 0.f);
        for (std::size_t s = 0; s < b; ++s) {
          for (std::size_t o = 0; o < d.out; ++o) {
            const float* w = &d.w[o * d.in];
            float v = d.b[o];
            for (std::size_t i = 0; i < d.in; ++i) v += w[i] * act[l][s * d.in + i];
            pre[l][s * d.out + o] = v;
            act[l + 1][s * d.out + o] = d.relu ? (v > 0.f ? v : 0.f) : v;
          }
        }
      }

      // d/dy of mean squared error = 2*(y - t)/b.
      std::vector<float> delta(b * out_dim);
      for (std::size_t s = 0; s < b; ++s) {
        for (std::size_t o = 0; o < out_dim; ++o) {
          delta[s * out_dim + o] =
              2.f * (act.back()[s * out_dim + o] - tb[s * out_dim + o]) / static_cast<float>(b);
        }
      }

      // Backward pass: accumulate gradients, propagate delta, then update weights.
      for (std::size_t li = layers_.size(); li-- > 0;) {
        Dense& d = layers_[li];
        std::vector<float> gw(d.in * d.out, 0.f);
        std::vector<float> gb(d.out, 0.f);
        for (std::size_t s = 0; s < b; ++s) {
          for (std::size_t o = 0; o < d.out; ++o) {
            const float dv = delta[s * d.out + o];
            gb[o] += dv;
            const float* a = &act[li][s * d.in];
            float* g = &gw[o * d.in];
            for (std::size_t i = 0; i < d.in; ++i) g[i] += dv * a[i];
          }
        }

        std::vector<float> prev(b * d.in, 0.f);
        if (li > 0) {
          for (std::size_t s = 0; s < b; ++s) {
            for (std::size_t o = 0; o < d.out; ++o) {
              const float dv = delta[s * d.out + o];
              const float* w = &d.w[o * d.in];
              for (std::size_t i = 0; i < d.in; ++i) prev[s * d.in + i] += dv * w[i];
            }
            for (std::size_t i = 0; i < d.in; ++i) {
              if (pre[li - 1][s * d.in + i] <= 0.f) prev[s * d.in + i] = 0.f;
            }
          }
        }

        for (std::size_t k = 0; k < d.w.size(); ++k) d.w[k] -= opt.lr * gw[k];
        for (std::size_t k = 0; k < d.b.size(); ++k) d.b[k] -= opt.lr * gb[k];
        if (li > 0) delta.swap(prev);
      }
    }
  }
  return mse(x, target);
}

bool Mlp::save(std::ostream& os) const {
  os << "MLP1\n";
  os << "layers " << layers_.size() << "\n";
  os << std::scientific << std::setprecision(9);
  for (const Dense& d : layers_) {
    os << "layer " << d.in << " " << d.out << " " << (d.relu ? "relu" : "linear") << "\n";
    for (const float w : d.w) os << w << " ";
    os << "\nb ";
    for (const float b : d.b) os << b << " ";
    os << "\n";
  }
  return static_cast<bool>(os);
}

bool Mlp::load(std::istream& is) {
  std::string magic;
  if (!(is >> magic) || magic != "MLP1") return false;
  std::string tag;
  std::size_t count = 0;
  if (!(is >> tag) || tag != "layers") return false;
  if (!(is >> count) || count == 0) return false;

  std::vector<Dense> loaded;
  loaded.reserve(count);
  for (std::size_t k = 0; k < count; ++k) {
    Dense d;
    std::string act;
    if (!(is >> tag) || tag != "layer") return false;
    if (!(is >> d.in >> d.out >> act)) return false;
    if (act != "relu" && act != "linear") return false;
    if (d.in == 0 || d.out == 0) return false;
    if (k > 0 && d.in != loaded.back().out) return false;
    d.relu = (act == "relu");
    d.w.resize(d.in * d.out);
    d.b.resize(d.out);
    for (float& w : d.w) {
      if (!(is >> w)) return false;
    }
    std::string bias_tag;
    if (!(is >> bias_tag) || bias_tag != "b") return false;
    for (float& b : d.b) {
      if (!(is >> b)) return false;
    }
    loaded.push_back(std::move(d));
  }
  layers_ = std::move(loaded);
  return true;
}

bool Mlp::save(const std::string& path) const {
  std::ofstream os(path);
  if (!os) return false;
  return save(os);
}

bool Mlp::load(const std::string& path) {
  std::ifstream is(path);
  if (!is) return false;
  return load(is);
}

}  // namespace phy::ai::nn
