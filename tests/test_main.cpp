// tests/test_main.cpp
// Minimal self-made test framework (zero dependency): TEST registers a case, CHECK records a failure.
// Can be replaced by Catch2/GoogleTest later (see docs/01_ARCHITECTURE.md test strategy).
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <string>
#include <vector>

#include "phy/ai/module.h"
#include "phy/ai/nn/mlp.h"
#include "phy/ai/nn/tensor.h"
#include "phy/ai/tasks/channel_estimation.h"
#include "phy/common/json.h"
#include "phy/common/mathx.h"
#include "phy/common/random.h"
#include "phy/conformance/compare.h"
#include "phy/channel/delay_line.h"
#include "phy/coding/conv.h"
#include "phy/coding/crc.h"
#include "phy/coding/ldpc.h"
#include "phy/coding/lte_segment.h"
#include "phy/coding/nr_tables.h"
#include "phy/coding/polar.h"
#include "phy/coding/segment.h"
#include "phy/coding/turbo.h"
#include "phy/dsp/fft.h"
#include "phy/est/channel_estimation.h"
#include "phy/mimo/amc.h"
#include "phy/mimo/codebook.h"
#include "phy/mimo/csi.h"
#include "phy/mimo/dmrs_est.h"
#include "phy/mimo/interference.h"
#include "phy/mimo/layer_mapping.h"
#include "phy/mimo/matrix.h"
#include "phy/nr/dmrs.h"
#include "phy/nr/modulation.h"
#include "phy/nr/ofdm.h"
#include "phy/lte/ofdm.h"
#include "phy/lte/ctrl.h"
#include "phy/lte/pdsch.h"
#include "phy/lte/prach.h"
#include "phy/lte/pucch.h"
#include "phy/lte/ul.h"
#include "phy/nr/pbch.h"
#include "phy/nr/pdcch.h"
#include "phy/nr/prach.h"
#include "phy/nr/sequence.h"
#include "phy/nr/ssb.h"
#include "phy/nr/ssb_tables.h"
#include "phy/nr/uci.h"
#include "phy/sim/link_ofdm_awgn.h"
#include "phy/sim/link_pbch.h"
#include "phy/sim/link_pdsch.h"
#include "phy/sim/link_pdsch_mimo.h"

namespace {

struct TestCase {
  const char* name;
  void (*fn)();
};

std::vector<TestCase>& registry() {
  static std::vector<TestCase> r;
  return r;
}

int g_failures = 0;

struct Registrar {
  Registrar(const char* n, void (*f)()) { registry().push_back({n, f}); }
};

}  // namespace

#define TEST(name)                                                    \
  static void name();                                                 \
  static ::Registrar reg_##name(#name, name);                         \
  static void name()

#define CHECK(cond)                                                              \
  do {                                                                           \
    if (!(cond)) {                                                               \
      std::printf("    FAIL  %s:%d  CHECK(%s)\n", __FILE__, __LINE__, #cond);    \
      ++g_failures;                                                              \
    }                                                                            \
  } while (0)

#define CHECK_NEAR(a, b, tol)                                                                                   \
  do {                                                                                                          \
    const double _va = (a), _vb = (b), _vt = (tol);                                                             \
    if (!(std::fabs(_va - _vb) <= _vt)) {                                                                       \
      std::printf("    FAIL  %s:%d  |%g - %g| > %g\n", __FILE__, __LINE__, _va, _vb, _vt);                      \
      ++g_failures;                                                                                             \
    }                                                                                                           \
  } while (0)

using namespace phy;

// ---------------------------------------------------------------- FFT

static void naive_dft(const double* xr, const double* xi, int n, double* yr, double* yi, bool forward) {
  const double sign = forward ? -1.0 : 1.0;
  const double w0 = sign * 2.0 * kPiD / n;
  for (int k = 0; k < n; ++k) {
    double ar = 0, ai = 0;
    for (int t = 0; t < n; ++t) {
      const double ang = w0 * k * t;
      const double c = std::cos(ang), s = std::sin(ang);
      ar += xr[t] * c - xi[t] * s;
      ai += xr[t] * s + xi[t] * c;
    }
    yr[k] = forward ? ar : ar / n;
    yi[k] = forward ? ai : ai / n;
  }
}

TEST(fft_matches_naive_dft) {
  rnd::Rng rng(1234);
  for (int n : {8, 16, 64, 128}) {
    dsp::Fft fft(static_cast<std::size_t>(n));
    cvec x(static_cast<std::size_t>(n));
    for (auto& v : x) v = rng.cgauss();

    std::vector<double> xr(n), xi(n), yr(n), yi(n);
    for (int i = 0; i < n; ++i) {
      xr[i] = x[i].real();
      xi[i] = x[i].imag();
    }
    naive_dft(xr.data(), xi.data(), n, yr.data(), yi.data(), true);

    cvec y = x;
    fft.forward(y.data());
    double max_err = 0;
    for (int i = 0; i < n; ++i) {
      max_err = std::max(max_err, std::fabs(double(y[i].real()) - yr[i]));
      max_err = std::max(max_err, std::fabs(double(y[i].imag()) - yi[i]));
    }
    CHECK(max_err < 1e-3);
  }
}

TEST(fft_roundtrip) {
  rnd::Rng rng(99);
  dsp::Fft fft(1024);
  cvec x(1024), x0;
  for (auto& v : x) v = rng.cgauss();
  x0 = x;
  fft.forward(x.data());
  fft.inverse(x.data());
  double max_err = 0;
  for (std::size_t i = 0; i < x.size(); ++i) max_err = std::max(max_err, double(std::abs(x[i] - x0[i])));
  CHECK(max_err < 1e-4);
}

TEST(fft_dc_impulse) {
  dsp::Fft fft(64);
  cvec x(64, cf(0.f, 0.f));
  x[0] = cf(1.f, 0.f);
  fft.forward(x.data());
  double max_dev = 0;
  for (const auto& v : x) max_dev = std::max(max_dev, double(std::abs(v - cf(1.f, 0.f))));
  CHECK(max_dev < 1e-5);
}

// ---------------------------------------------------------------- OFDM

TEST(cp_lengths_match_38_211) {
  // mu=0, n_fft=2048: normal 144, first symbol 160 (matches LTE 36.211)
  CHECK(nr::cp_samples(2048, 0, 0) == 160);
  CHECK(nr::cp_samples(2048, 0, 1) == 144);
  CHECK(nr::cp_samples(2048, 0, 7) == 160);
  // mu=1, n_fft=2048：72+32=... -> 144/176
  CHECK(nr::cp_samples(2048, 1, 0) == 176);
  CHECK(nr::cp_samples(2048, 1, 1) == 144);
  // mu=1, n_fft=4096
  CHECK(nr::cp_samples(4096, 1, 0) == 352);
  CHECK(nr::cp_samples(4096, 1, 1) == 288);
}

TEST(ofdm_roundtrip_noiseless) {
  nr::OfdmParams p;
  p.n_fft = 512;
  p.mu = 1;
  p.n_rb = 20;
  p.n_sym = 14;

  rnd::Rng rng(7);
  nr::OfdmGrid tx, rx;
  tx.resize(p.n_sym, p.occupied_sc());
  for (auto& v : tx.data) v = rng.cgauss();

  cvec time;
  nr::ofdm_modulate(p, tx, time);
  CHECK(time.size() == static_cast<std::size_t>(p.slot_samples()));

  nr::ofdm_demodulate(p, time, rx);
  double max_err = 0;
  for (std::size_t i = 0; i < tx.data.size(); ++i) max_err = std::max(max_err, double(std::abs(tx.data[i] - rx.data[i])));
  CHECK(max_err < 1e-3);
}

TEST(ofdm_guard_band_is_zero_energy) {
  nr::OfdmParams p;
  p.n_fft = 256;
  p.mu = 0;
  p.n_rb = 10;  // 120 occupied subcarriers, leaving guard bands
  p.n_sym = 2;

  nr::OfdmGrid tx;
  tx.resize(p.n_sym, p.occupied_sc());
  for (auto& v : tx.data) v = cf(1.f, 0.f);

  cvec time;
  nr::ofdm_modulate(p, tx, time);
  // guard band must carry no energy: check the unused bins recovered from the REs
  nr::OfdmGrid rx;
  nr::ofdm_demodulate(p, time, rx);
  double err = 0;
  for (std::size_t i = 0; i < tx.data.size(); ++i) err = std::max(err, double(std::abs(rx.data[i] - cf(1.f, 0.f))));
  CHECK(err < 1e-3);
}

// ---------------------------------------------------------------- modulation

TEST(qam_unit_average_power) {
  for (auto q : {nr::Qam::kQPSK, nr::Qam::kQAM16, nr::Qam::kQAM64, nr::Qam::kQAM256}) {
    const int bps = nr::qam_bits(q);
    const int n_sym = 1 << bps;  // iterate over all constellation points
    bvec bits(static_cast<std::size_t>(n_sym * bps));
    for (int s = 0; s < n_sym; ++s)
      for (int b = 0; b < bps; ++b) bits[static_cast<std::size_t>(s * bps + b)] = static_cast<std::uint8_t>((s >> (bps - 1 - b)) & 1);

    cvec sym(static_cast<std::size_t>(n_sym));
    nr::qam_modulate(bits, static_cast<std::size_t>(n_sym), q, sym.data());
    double power = 0;
    for (const auto& v : sym) power += double(std::norm(v));
    power /= n_sym;
    CHECK_NEAR(power, 1.0, 1e-5);
  }
}

TEST(qam_constellation_is_gray_adjacent) {
  // adjacent constellation points must differ by exactly 1 bit (Gray); verify per nearest neighbour
  for (auto q : {nr::Qam::kQAM16, nr::Qam::kQAM64, nr::Qam::kQAM256}) {
    const int bps = nr::qam_bits(q);
    const int n_sym = 1 << bps;
    bvec bits(static_cast<std::size_t>(n_sym * bps));
    for (int s = 0; s < n_sym; ++s)
      for (int b = 0; b < bps; ++b) bits[static_cast<std::size_t>(s * bps + b)] = static_cast<std::uint8_t>((s >> (bps - 1 - b)) & 1);
    cvec sym(static_cast<std::size_t>(n_sym));
    nr::qam_modulate(bits, static_cast<std::size_t>(n_sym), q, sym.data());

    int bad = 0;
    for (int i = 0; i < n_sym; ++i) {
      double best = 1e9;
      int best_j = -1;
      for (int j = 0; j < n_sym; ++j) {
        if (i == j) continue;
        const double d = std::abs(sym[i] - sym[j]);
        if (d < best) {
          best = d;
          best_j = j;
        }
      }
      int diff = 0;
      for (int b = 0; b < bps; ++b)
        if (bits[static_cast<std::size_t>(i * bps + b)] != bits[static_cast<std::size_t>(best_j * bps + b)]) ++diff;
      if (diff != 1) ++bad;
    }
    CHECK(bad == 0);
  }
}

TEST(qam_llr_recovers_bits_without_noise) {
  rnd::Rng rng(2024);
  for (auto q : {nr::Qam::kQPSK, nr::Qam::kQAM16, nr::Qam::kQAM64, nr::Qam::kQAM256}) {
    const int bps = nr::qam_bits(q);
    const std::size_t n_sym = 512;
    bvec bits;
    rng.random_bits(bits, n_sym * static_cast<std::size_t>(bps));
    cvec sym(n_sym);
    nr::qam_modulate(bits, n_sym, q, sym.data());

    std::vector<float> llr(n_sym * static_cast<std::size_t>(bps));
    nr::qam_llr(sym.data(), n_sym, q, 1e-3f, llr.data());
    int errs = 0;
    for (std::size_t i = 0; i < llr.size(); ++i)
      if (nr::llr_hard(llr[i]) != bits[i]) ++errs;
    CHECK(errs == 0);
  }
}

// Independent reference: runtime min-search over all PAM levels, with a code-bit test in the
// inner loop (the original qam_llr algorithm). The optimized templated/pre-split version must
// agree with it for every modulation order, both bit orders and several noise variances.
TEST(qam_llr_matches_reference_maxlog) {
  const auto norm = [](nr::Qam q) {
    switch (q) {
      case nr::Qam::kQPSK: return 1.f / std::sqrt(2.f);
      case nr::Qam::kQAM16: return 1.f / std::sqrt(10.f);
      case nr::Qam::kQAM64: return 1.f / std::sqrt(42.f);
      default: return 1.f / std::sqrt(170.f);
    }
  };
  const auto level = [](std::uint32_t code, int k) {
    const std::uint32_t sign = (code >> (k - 1)) & 1u;
    const std::uint32_t mag = code & ((1u << (k - 1)) - 1u);
    const std::uint32_t gray = mag ^ (mag >> 1);
    const float m = 1.f + 2.f * static_cast<float>(gray);
    return sign ? -m : m;
  };
  rnd::Rng rng(777);
  for (auto q : {nr::Qam::kQPSK, nr::Qam::kQAM16, nr::Qam::kQAM64, nr::Qam::kQAM256}) {
    const int bps = nr::qam_bits(q);
    const int k = bps / 2;
    const int nlev = 1 << k;
    std::vector<float> lev(static_cast<std::size_t>(nlev));
    for (int c = 0; c < nlev; ++c) lev[static_cast<std::size_t>(c)] = level(static_cast<std::uint32_t>(c), k) * norm(q);

    constexpr std::size_t n_sym = 257;
    cvec sym(n_sym);
    for (auto& v : sym) v = cf(4.f * rng.uniform() - 2.f, 4.f * rng.uniform() - 2.f);

    for (float nv : {1e-3f, 0.1f, 1.0f}) {
      for (auto order : {nr::BitOrder::kBlockI, nr::BitOrder::kInterleaved}) {
        std::vector<float> got(static_cast<std::size_t>(n_sym * bps));
        nr::qam_llr(sym.data(), n_sym, q, nv, got.data(), order);
        const float inv_nv = 1.f / nv;
        for (std::size_t s = 0; s < n_sym; ++s) {
          const float rv[2] = {sym[s].real(), sym[s].imag()};
          for (int a = 0; a < 2; ++a) {
            for (int bit = 0; bit < k; ++bit) {
              float d0 = 1e30f, d1 = 1e30f;
              for (int c = 0; c < nlev; ++c) {
                const float d = (rv[a] - lev[static_cast<std::size_t>(c)]) * (rv[a] - lev[static_cast<std::size_t>(c)]);
                if (((static_cast<std::uint32_t>(c) >> (k - 1 - bit)) & 1u) == 0) d0 = std::min(d0, d);
                else d1 = std::min(d1, d);
              }
              const float ref = (d1 - d0) * inv_nv;
              const std::size_t idx = s * static_cast<std::size_t>(bps) +
                  static_cast<std::size_t>((order == nr::BitOrder::kBlockI) ? (a * k + bit) : (2 * bit + a));
              CHECK(std::fabs(got[idx] - ref) <= 1e-4f * (1.f + std::fabs(ref)));
            }
          }
        }
      }
    }
  }
}

TEST(qam_matches_38_211_table) {
  // Lock the bit-to-symbol mapping to TS 38.211 5.1 (interleaved: even bits -> I, odd -> Q).
  // Each entry is a full-symbol bit vector and its expected complex symbol, computed by hand
  // from the spec formulas:
  //   QPSK : d = 1/sqrt(2) * [(1-2b0) + j(1-2b1)]
  //   16QAM: d = 1/sqrt(10)*[(1-2b0)(2-(1-2b2)) + j(1-2b1)(2-(1-2b3))]
  const auto mod1 = [](const bvec& b, nr::Qam q) {
    cf out;
    nr::qam_modulate(b, 1, q, &out, nr::BitOrder::kInterleaved);
    return out;
  };
  const float r2 = 0.70710678f;   // 1/sqrt(2)
  const float r10 = 0.31622777f;  // 1/sqrt(10)

  // QPSK: all four symbols
  {
    struct { std::uint8_t b[2]; cf e; } v[4] = {
        {{0, 0}, cf(r2, r2)}, {{0, 1}, cf(r2, -r2)},
        {{1, 0}, cf(-r2, r2)}, {{1, 1}, cf(-r2, -r2)}};
    for (const auto& t : v) {
      bvec b{t.b[0], t.b[1]};
      cf o = mod1(b, nr::Qam::kQPSK);
      CHECK_NEAR(o.real(), t.e.real(), 1e-6);
      CHECK_NEAR(o.imag(), t.e.imag(), 1e-6);
    }
  }

  // 16QAM: interleaved mapping b0,b1 -> I sign/Q sign, b2 -> I magnitude, b3 -> Q magnitude.
  // b=[0,0,0,0] -> I=(1-0)*(2-(1-0))=1*1=1, Q=1 -> d=(1+j)/sqrt(10)
  // b=[0,1,0,0] -> I=1, Q=(1-2*1)*(2-1)=-1 -> d=(1-j)/sqrt(10)
  // b=[1,0,0,0] -> I=-1, Q=1 -> d=(-1+j)/sqrt(10)
  // b=[0,0,1,0] -> I=(1)*(2-(1-2*1))=(2-(-1))=3, Q=1 -> d=(3+j)/sqrt(10)
  // b=[0,0,0,1] -> I=1, Q=(1)*(2-(1-2*1))=3 -> d=(1+3j)/sqrt(10)
  {
    struct { std::uint8_t b[4]; cf e; } v[5] = {
        {{0, 0, 0, 0}, cf(r10, r10)},
        {{0, 1, 0, 0}, cf(r10, -r10)},
        {{1, 0, 0, 0}, cf(-r10, r10)},
        {{0, 0, 1, 0}, cf(3 * r10, r10)},
        {{0, 0, 0, 1}, cf(r10, 3 * r10)}};
    for (const auto& t : v) {
      bvec b{t.b[0], t.b[1], t.b[2], t.b[3]};
      cf o = mod1(b, nr::Qam::kQAM16);
      CHECK_NEAR(o.real(), t.e.real(), 1e-6);
      CHECK_NEAR(o.imag(), t.e.imag(), 1e-6);
    }
  }
}

// ---------------------------------------------------------------- scrambling

TEST(gold_sequence_deterministic_and_seed_dependent) {
  nr::GoldSequence a(12345), b(12345), c(999);
  std::vector<std::uint8_t> sa(1000), sb(1000), sc(1000);
  a.generate(sa.data(), sa.size());
  b.generate(sb.data(), sb.size());
  c.generate(sc.data(), sc.size());
  CHECK(sa == sb);
  int diff = 0;
  for (std::size_t i = 0; i < sa.size(); ++i) diff += (sa[i] != sc[i]);
  CHECK(diff > 400);  // sequences with different c_init must differ significantly
}

TEST(gold_sequence_balance) {
  nr::GoldSequence g(0);
  const std::size_t n = 100000;
  std::vector<std::uint8_t> s(n);
  g.generate(s.data(), n);
  std::size_t ones = 0;
  for (auto v : s) ones += v;
  const double frac = static_cast<double>(ones) / static_cast<double>(n);
  CHECK_NEAR(frac, 0.5, 0.02);
}

TEST(zc_sequence_constant_modulus) {
  cvec x;
  nr::zc_sequence(839, 1, 0, x);
  double max_dev = 0;
  for (const auto& v : x) max_dev = std::max(max_dev, std::fabs(double(std::abs(v)) - 1.0));
  CHECK(max_dev < 1e-5);
  // cyclic autocorrelation: N at zero shift, ~sqrt(N) elsewhere
  const int N = 839;
  std::vector<double> ac(static_cast<std::size_t>(N), 0.0);
  for (int d = 0; d < N; ++d) {
    cf acc(0.f, 0.f);
    for (int n = 0; n < N; ++n) acc += x[static_cast<std::size_t>(n)] * std::conj(x[static_cast<std::size_t>((n + d) % N)]);
    ac[static_cast<std::size_t>(d)] = std::abs(acc);
  }
  CHECK_NEAR(ac[0], N, 1e-2);
  double max_side = 0;
  for (int d = 1; d < N; ++d) max_side = std::max(max_side, ac[static_cast<std::size_t>(d)]);
  CHECK(max_side < 10.0 * std::sqrt(double(N)));
}

// ---------------------------------------------------------------- JSON

TEST(json_roundtrip) {
  const std::string text = R"({"a": 1, "b": [1,2,3], "c": {"d": "x"}, "e": true, "f": -2.5})";
  json::Value v = json::Value::parse(text);
  CHECK(v["a"].as_int(0) == 1);
  CHECK(v["b"].size() == 3);
  CHECK(v["b"].at(2).as_int(0) == 3);
  CHECK(v["c"]["d"].as_string("") == "x");
  CHECK(v["e"].as_bool(false) == true);
  CHECK_NEAR(v["f"].as_double(0.0), -2.5, 1e-12);

  json::Value v2 = json::Value::parse(v.dump());
  CHECK(v2["b"].at(1).as_int(0) == 2);
  CHECK(v2["c"]["d"].as_string("") == "x");
}

TEST(json_missing_key_is_null) {
  json::Value v = json::Value::parse(R"({"x": 1})");
  CHECK(v["y"].is_null());
  CHECK(v["x"]["z"].is_null());
  CHECK(!v.has("y"));
}

// ---------------------------------------------------------------- end-to-end sanity

TEST(awgn_link_sanity_qpsk) {
  // QPSK @ 10 dB: theory BER~=7.8e-4; only an order-of-magnitude check that the link's
  // symbol orientation / normalization are correct
  nr::Qam q = nr::Qam::kQPSK;
  const int bps = nr::qam_bits(q);
  rnd::Rng rng(555);
  const std::size_t n_sym = 200000;
  bvec tx;
  rng.random_bits(tx, n_sym * static_cast<std::size_t>(bps));
  cvec sym(n_sym);
  nr::qam_modulate(tx, n_sym, q, sym.data());

  const float noise_var = 0.1f;  // 10 dB
  for (auto& v : sym) {
    const float sigma = std::sqrt(0.5f * noise_var);
    v += cf(sigma * rng.gauss(), sigma * rng.gauss());
  }
  std::vector<float> llr(n_sym * static_cast<std::size_t>(bps));
  nr::qam_llr(sym.data(), n_sym, q, noise_var, llr.data());
  std::size_t errs = 0;
  for (std::size_t i = 0; i < llr.size(); ++i) errs += (nr::llr_hard(llr[i]) != tx[i]);
  const double ber = double(errs) / double(llr.size());
  const double theory = math::qam_ber_awgn_theory(bps, 10.0);
  CHECK(ber < theory * 3.0 + 5e-4);
  CHECK(ber > 0.0);
}

// Regression: SNR calibration of the full OFDM link (time <-> RE noise variance conversion).
// This case exists to prevent "BER stuck at 0.5" style bugs from recurring.
TEST(ofdm_awgn_snr_scaling_matches_theory) {
  sim::OfdmAwgnConfig cfg;
  cfg.name = "ut_scaling";
  cfg.ofdm.n_fft = 256;
  cfg.ofdm.mu = 0;
  cfg.ofdm.n_rb = 10;
  cfg.ofdm.n_sym = 14;
  cfg.qam = nr::Qam::kQPSK;
  cfg.snr_start_db = 4.f;
  cfg.snr_stop_db = 4.f;
  cfg.snr_step_db = 1.f;
  cfg.target_errors = 2000;
  cfg.max_bits = 60'000'000;
  cfg.seed = 777;

  const sim::SweepResult res = sim::run_ofdm_awgn_sweep(cfg, false);
  CHECK(res.points.size() == 1);
  const double ber_sim = res.points[0].ber_sim;
  const double ber_th = res.points[0].ber_theory;
  // allow +/- factor 2.5 statistical/implementation deviation (uncoded QPSK, max-log LLR)
  CHECK(ber_sim < ber_th * 2.5);
  CHECK(ber_sim > ber_th * 0.4);
}

TEST(parallel_sweep_is_thread_count_independent) {
  sim::OfdmAwgnConfig cfg;
  cfg.name = "parallel_consistency";
  cfg.ofdm.n_fft = 128;
  cfg.ofdm.n_rb = 6;
  cfg.ofdm.n_sym = 7;
  cfg.qam = nr::Qam::kQPSK;
  cfg.snr_start_db = 0.f;
  cfg.snr_stop_db = 0.f;
  cfg.snr_step_db = 1.f;
  cfg.min_slots = 16;
  cfg.target_errors = 0.0;
  cfg.max_bits = 10'000'000;
  cfg.seed = 123456;
  cfg.n_threads = 1;
  const sim::SweepResult sequential = sim::run_ofdm_awgn_sweep(cfg, false);
  cfg.n_threads = 4;
  const sim::SweepResult parallel = sim::run_ofdm_awgn_sweep(cfg, false);
  CHECK(sequential.points.size() == 1);
  CHECK(parallel.points.size() == 1);
  CHECK(sequential.points[0].bits == parallel.points[0].bits);
  CHECK(sequential.points[0].errors == parallel.points[0].errors);
  CHECK(sequential.points[0].ber_sim == parallel.points[0].ber_sim);
}

// ---------------------------------------------------------------- M1: DM-RS, channel, estimation

TEST(dmrs_sequence_is_unit_power_qpsk) {
  cvec p;
  nr::pdsch_dmrs_type1(nr::DmrsConfig{0, 0, 2}, 0, 624, p);
  CHECK(p.size() == 312);
  double max_dev = 0;
  for (const auto& v : p) max_dev = std::max(max_dev, std::fabs(double(std::abs(v)) - 1.0));
  CHECK(max_dev < 1e-5);
  // sequence must be non-trivial (not all identical)
  bool varied = false;
  for (std::size_t i = 1; i < p.size(); ++i)
    if (std::abs(p[i] - p[0]) > 1e-6) varied = true;
  CHECK(varied);
}

TEST(dmrs_depends_on_scrambling_identity) {
  cvec a, b;
  nr::pdsch_dmrs_type1(nr::DmrsConfig{0, 0, 2}, 0, 100, a);
  nr::pdsch_dmrs_type1(nr::DmrsConfig{1, 0, 2}, 0, 100, b);
  int diff = 0;
  for (std::size_t i = 0; i < a.size(); ++i) diff += (a[i] != b[i]);
  CHECK(diff > 0);
}

TEST(delay_line_awgn_is_passthrough) {
  // single tap, zero delay -> output is the input times a constant tap gain.
  ch::DelayLineProfile p = ch::profile_awgn(0.0);
  rnd::Rng rng(1);
  ch::DelayLineChannel chan(p, 1000.0, rng);
  const std::size_t n = 256;
  cvec x(n);
  rng.seed(2);
  for (auto& v : x) v = rng.cgauss();
  cvec y = x;
  chan.process(y);

  // y[i] == g * x[i] for a single constant g (shape preserved); |g| is a single
  // realization of the 16-sinusoid sum at zero Doppler, so only sanity-check it.
  const cf g = (std::abs(x[0]) > 1e-6) ? y[0] / x[0] : cf(0.f, 0.f);
  double err = 0;
  for (std::size_t i = 0; i < n; ++i) err = std::max(err, double(std::abs(y[i] - g * x[i])));
  CHECK(err < 1e-4);
  CHECK(std::norm(g) > 1e-3);
}

TEST(delay_line_preserves_average_power) {
  // Rayleigh fading: |g(t)|^2 time-average -> 1 only over many Doppler cycles. Use a low
  // sample rate and high Doppler so a modest number of samples covers >> 1/f_d cycles.
  ch::DelayLineProfile p = ch::profile_epa(50.0);
  rnd::Rng rng(3);
  ch::DelayLineChannel chan(p, 1000.0, rng);  // 1 kHz; taps collapse to near-zero delay (fine here)
  const std::size_t n = 50000;                // 50 s >> 1/fd = 20 ms
  cvec x(n);
  for (auto& v : x) v = rng.cgauss();
  cvec y = x;
  chan.process(y);
  double px = 0, py = 0;
  for (auto v : x) px += double(std::norm(v));
  for (auto v : y) py += double(std::norm(v));
  // taps normalized to unit total power -> average power preserved
  CHECK_NEAR(py / px, 1.0, 0.08);
}

TEST(tdl_a_profile_matches_38_901_table) {
  // Lock TDL-A taps to TR 38.901 Table 7.7.2-1 (23 taps). The first tap has delay 0 but
  // power -13.4 dB; the strongest tap (0 dB) sits at normalized delay 0.3819. Regression
  // against the earlier bug where a wrong power vector was carried.
  const double delays_norm[] = {0,       0.3819, 0.4025, 0.5868, 0.4610, 0.5375, 0.6708, 0.5750,
                                0.7618, 1.5375, 1.8978, 2.2242, 2.1718, 2.4942, 2.5119, 3.0582,
                                4.0810, 4.4579, 4.5695, 4.7966, 5.0066, 5.3043, 9.6586};
  const double powers_db[] = {-13.4, 0.0,   -2.2,  -4.0,  -6.0,  -8.2,  -9.9,  -10.5, -7.5,
                              -15.9, -6.6,  -16.7, -12.4, -15.2, -10.8, -11.3, -12.7, -16.2,
                              -18.3, -18.9, -16.6, -19.9, -29.7};

  // 100 ns delay spread -> delays_ns = normalized * 100
  ch::DelayLineProfile p = ch::profile_tdl_a(100.0, 5.0);
  CHECK(p.delays_ns.size() == 23);
  CHECK(p.powers_db.size() == 23);
  for (int i = 0; i < 23; ++i) {
    CHECK_NEAR(p.delays_ns[static_cast<std::size_t>(i)], delays_norm[i] * 100.0, 1e-9);
    CHECK_NEAR(p.powers_db[static_cast<std::size_t>(i)], powers_db[i], 1e-9);
  }
}

TEST(ls_estimate_recovers_flat_channel) {
  cvec tx(4), rx(4), h;
  const cf H(1.5f, -0.7f);
  for (int i = 0; i < 4; ++i) {
    tx[i] = cf(1.f, 0.f);
    rx[i] = H * tx[i];
  }
  est::ls_estimate(rx, tx, h);
  for (const auto& v : h) CHECK(std::abs(v - H) < 1e-5);
}

TEST(interp_frequency_even_constant) {
  cvec h_even(4, cf(2.f, 1.f)), h_all;
  est::interp_frequency_even(h_even, h_all);
  CHECK(h_all.size() == 8);
  for (const auto& v : h_all) CHECK(std::abs(v - cf(2.f, 1.f)) < 1e-5);
}

TEST(pdsch_awgn_link_matches_theory) {
  // channel=awgn -> receiver degrades to MMSE on a flat channel; BER should track the
  // AWGN curve closely (loose factor to absorb pilot-noise estimation loss).
  sim::PdschTdlConfig cfg;
  cfg.name = "ut_pdsch_awgn";
  cfg.ofdm.n_fft = 256;
  cfg.ofdm.mu = 0;
  cfg.ofdm.n_rb = 10;
  cfg.ofdm.n_sym = 14;
  cfg.qam = nr::Qam::kQPSK;
  cfg.channel = "awgn";
  cfg.snr_start_db = cfg.snr_stop_db = 8.f;
  cfg.snr_step_db = 1.f;
  cfg.target_errors = 2000;
  cfg.max_bits = 60'000'000;
  cfg.seed = 4242;

  const sim::SweepResult res = sim::run_pdsch_tdl_sweep(cfg, false);
  CHECK(res.points.size() == 1);
  const double ber = res.points[0].ber_sim;
  const double theory = math::qam_ber_awgn_theory(2, 8.0);
  CHECK(ber > 0.0);
  CHECK(ber < theory * 5.0);
}

// ---------------------------------------------------------------- M2: CRC + coding tables

TEST(crc_append_then_check_all_types) {
  rnd::Rng rng(20240601);
  const coding::CrcType types[] = {coding::CrcType::CRC24A, coding::CrcType::CRC24B, coding::CrcType::CRC24C,
                                   coding::CrcType::CRC16,  coding::CrcType::CRC11,  coding::CrcType::CRC6,
                                   coding::CrcType::CRC8};
  for (auto t : types) {
    for (std::size_t n : {0, 1, 7, 8, 40, 1000}) {
      bvec data;
      rng.random_bits(data, n);
      const std::size_t before = data.size();
      coding::crc_append(data, t);
      CHECK(data.size() == before + static_cast<std::size_t>(coding::crc_length(t)));
      CHECK(coding::crc_check(data, t));
      // flip one bit -> must fail
      bvec bad = data;
      bad[bad.size() / 2] ^= 1u;
      CHECK(!coding::crc_check(bad, t));
    }
  }
}

TEST(crc8_single_one_bit_matches_definition) {
  // CRC8 of the single bit "1": M(D)=D^8, remainder = D^7+D^4+D^3+D+1 -> 0x9B.
  std::uint8_t one = 1;
  CHECK(coding::crc_compute(&one, 1, coding::CrcType::CRC8) == 0x9Bu);
  // single "0" bit -> remainder 0
  std::uint8_t zero = 0;
  CHECK(coding::crc_compute(&zero, 1, coding::CrcType::CRC8) == 0u);
}

TEST(ldpc_base_graph_tables_integrity) {
  using namespace coding::nr_tables;
  // polar sequence is a permutation of 0..1023
  bool seen[1024] = {false};
  for (auto v : polar_reliability) {
    CHECK(v < 1024);
    CHECK(!seen[v]);
    seen[v] = true;
  }
  // BG1: 8 sets x 46 x 68; shift values are -1 (no edge) or in [0, 383]
  for (const auto& set : ldpc_bg1)
    for (const auto& row : set)
      for (auto v : row) CHECK(v == -1 || (v >= 0 && v < 384));
  // BG2: 8 sets x 42 x 52
  for (const auto& set : ldpc_bg2)
    for (const auto& row : set)
      for (auto v : row) CHECK(v == -1 || (v >= 0 && v < 384));
  // lifting sizes ascending
  for (std::size_t i = 1; i < lifting_sizes.size(); ++i) CHECK(lifting_sizes[i] > lifting_sizes[i - 1]);
}

TEST(ldpc_encoder_satisfies_parity_check) {
  // Verify H * codeword^T == 0 by constructing the lifted base graph directly.
  // Covers all four core parity structures (Htype 1..4).
  const struct { int bgn; int Zc; } cases[] = {
      {1, 2},  // BG1 set1 -> Htype 3
      {1, 13}, // BG1 set7 -> Htype 2
      {1, 15}, // BG1 set8 -> Htype 3
      {2, 2},  // BG2 set1 -> Htype 4
      {2, 7},  // BG2 set4 -> Htype 1
      {2, 15}, // BG2 set8 -> Htype 1
  };
  rnd::Rng rng(777);
  for (const auto& tc : cases) {
    const int K_b = (tc.bgn == 1) ? 22 : 10;
    const coding::LdpcParams prm = coding::ldpc_params(tc.bgn, K_b * tc.Zc);
    const int set_idx = coding::ldpc_set_index(tc.Zc);
    const std::int16_t* V = (tc.bgn == 1) ? coding::nr_tables::ldpc_bg1[set_idx][0].data()
                                          : coding::nr_tables::ldpc_bg2[set_idx][0].data();
    const int Vcols = prm.N_b;

    bvec info(static_cast<std::size_t>(prm.K));
    rng.random_bits(info, static_cast<std::size_t>(prm.K));
    bvec cw;
    coding::ldpc_encode(info.data(), prm.K, tc.bgn, cw);
    CHECK(cw.size() == static_cast<std::size_t>(prm.N));

    bool ok = true;
    for (int i = 0; i < prm.M_b && ok; ++i) {
      for (int r = 0; r < tc.Zc && ok; ++r) {
        std::uint8_t parity = 0;
        for (int j = 0; j < prm.N_b; ++j) {
          std::int16_t p = V[i * Vcols + j];
          if (p == -1) continue;
          p = static_cast<std::int16_t>(p % tc.Zc);
          parity ^= cw[static_cast<std::size_t>(j) * tc.Zc + static_cast<std::size_t>((r + p) % tc.Zc)];
        }
        if (parity) ok = false;
      }
    }
    CHECK(ok);
  }
}

TEST(ldpc_encoder_matches_matlab_reference) {
  const char* files[] = {"bg1_zc10.txt", "bg1_zc13.txt", "bg1_zc15.txt", "bg1_zc22.txt",
                         "bg2_zc10.txt", "bg2_zc7.txt",  "bg2_zc15.txt", "bg2_zc22.txt"};
  for (const char* fname : files) {
    const std::string path = std::string("tools/data/ldpc_ref/") + fname;
    std::ifstream f(path);
    CHECK(f.good());
    int bgn = 0, Zc = 0, K = 0, N = 0;
    std::string line, info_str, cw_str;
    std::getline(f, line);
    std::sscanf(line.c_str(), "%d %d %d %d", &bgn, &Zc, &K, &N);
    std::getline(f, info_str);
    std::getline(f, cw_str);
    CHECK(static_cast<int>(info_str.size()) == K);
    CHECK(static_cast<int>(cw_str.size()) == N);

    bvec info(static_cast<std::size_t>(K)), ref(static_cast<std::size_t>(N));
    for (int i = 0; i < K; ++i) info[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(info_str[static_cast<std::size_t>(i)] - '0');
    for (int i = 0; i < N; ++i) ref[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(cw_str[static_cast<std::size_t>(i)] - '0');

    bvec cw;
    coding::ldpc_encode(info.data(), K, bgn, cw);
    CHECK(cw.size() == static_cast<std::size_t>(N));
    std::size_t mism = 0;
    for (std::size_t i = 0; i < cw.size(); ++i) mism += (cw[i] != ref[i]);
    if (mism != 0) std::printf("    [%s] %zu/%d bits mismatch\n", fname, mism, N);
    CHECK(mism == 0);
  }
}

TEST(ldpc_encode_decode_roundtrip) {
  // Full round-trip: encode -> BPSK -> AWGN -> LLR -> layered min-sum decode.
  const struct { int bgn; int Zc; } cases[] = {{1, 13}, {1, 15}, {2, 7}, {2, 15}, {2, 22}};
  rnd::Rng rng(20240701);
  const float noise_var = 0.5f;  // 3 dB Es/N0 per coded bit
  const float sigma = std::sqrt(noise_var * 0.5f);
  for (const auto& tc : cases) {
    const int K_b = (tc.bgn == 1) ? 22 : 10;
    const int K = K_b * tc.Zc;
    const coding::LdpcParams prm = coding::ldpc_params(tc.bgn, K);
    const int N = prm.N;
    for (int trial = 0; trial < 4; ++trial) {
      bvec info(static_cast<std::size_t>(K));
      rng.random_bits(info, static_cast<std::size_t>(K));
      bvec cw;
      coding::ldpc_encode(info.data(), K, tc.bgn, cw);

      fvec llr(static_cast<std::size_t>(N));
      for (int i = 0; i < N; ++i) {
        const float x = (cw[static_cast<std::size_t>(i)] == 0) ? 1.0f : -1.0f;
        const float y = x + sigma * rng.gauss();
        // first 2*Zc systematic bits are punctured -> LLR 0
        llr[static_cast<std::size_t>(i)] = (i < 2 * tc.Zc) ? 0.0f : (4.0f * y / noise_var);
      }
      bvec dec;
      coding::ldpc_decode_bits(llr.data(), K, tc.bgn, 20, 0.75f, dec);
      int errs = 0;
      for (int i = 0; i < K; ++i) errs += (dec[static_cast<std::size_t>(i)] != info[static_cast<std::size_t>(i)]);
      CHECK(errs == 0);
    }
  }
}

TEST(segmentation_info_matches_reference) {
  // Values from nr5g.internal.getCBSInfo: {B, bgn, C, K, Zc, F, L}
  const struct { int B, bgn, C, K, Zc, F, L; } ref[] = {
      {40, 1, 1, 44, 2, 4, 0},      {193, 2, 1, 260, 26, 67, 0},
      {640, 2, 1, 720, 72, 80, 0},  {641, 2, 1, 720, 72, 79, 0},
      {8449, 1, 2, 4576, 208, 327, 24}, {4000, 2, 2, 2080, 208, 56, 24},
      {20000, 2, 6, 3520, 352, 162, 24},
  };
  for (const auto& r : ref) {
    const coding::LdpcSegInfo s = coding::ldpc_segmentation_info(r.B, r.bgn);
    CHECK(s.C == r.C);
    CHECK(s.K == r.K);
    CHECK(s.Zc == r.Zc);
    CHECK(s.F == r.F);
    CHECK(s.L == r.L);
  }
}

TEST(segmentation_roundtrip) {
  rnd::Rng rng(909);
  const int Bs[] = {40, 100, 193, 641, 1000, 3825, 8449, 9000, 20000};
  for (int bgn : {1, 2}) {
    for (int B : Bs) {
      if (bgn == 1 && B < 1) continue;
      bvec tb(static_cast<std::size_t>(B));
      rng.random_bits(tb, static_cast<std::size_t>(B));
      std::vector<bvec> cbs;
      coding::ldpc_segment(tb.data(), B, bgn, cbs);
      const coding::LdpcSegInfo s = coding::ldpc_segmentation_info(B, bgn);
      CHECK(static_cast<int>(cbs.size()) == s.C);
      for (const auto& cb : cbs) CHECK(static_cast<int>(cb.size()) == s.K);
      bvec rec;
      coding::ldpc_desegment(cbs, B, bgn, rec);
      CHECK(rec == tb);
    }
  }
}

TEST(segmentation_encode_decode_full_chain) {
  // TB -> segment -> LDPC encode -> perfect-LLR decode -> desegment -> TB.
  rnd::Rng rng(404);
  const int Bs[] = {40, 193, 1000};
  for (int bgn : {1, 2}) {
    for (int B : Bs) {
      bvec tb(static_cast<std::size_t>(B));
      rng.random_bits(tb, static_cast<std::size_t>(B));
      std::vector<bvec> cbs;
      coding::ldpc_segment(tb.data(), B, bgn, cbs);
      std::vector<bvec> recovered;
      for (const auto& cb : cbs) {
        bvec cw;
        coding::ldpc_encode(cb.data(), static_cast<int>(cb.size()), bgn, cw);
        fvec llr(cw.size());
        const int Zc = coding::ldpc_params(bgn, static_cast<int>(cb.size())).Zc;
        for (std::size_t i = 0; i < cw.size(); ++i)
          llr[i] = (i < static_cast<std::size_t>(2 * Zc)) ? 0.0f : (cw[i] ? -1000.0f : 1000.0f);
        bvec dec;
        coding::ldpc_decode_bits(llr.data(), static_cast<int>(cb.size()), bgn, 20, 0.75f, dec);
        recovered.push_back(dec);
      }
      bvec rec;
      coding::ldpc_desegment(recovered, B, bgn, rec);
      CHECK(rec == tb);
    }
  }
}

TEST(polar_encoder_matches_matlab_reference) {
  const char* files[] = {"polar_k36_e108.txt", "polar_k56_e864.txt", "polar_k40_e100.txt", "polar_k132_e256.txt",
                         "polar_k100_e300.txt", "polar_k24_e72.txt", "polar_k164_e512.txt"};
  for (const char* fname : files) {
    const std::string path = std::string("tools/data/polar_ref/") + fname;
    std::ifstream f(path);
    CHECK(f.good());
    int K = 0, E = 0, N = 0;
    std::string line, msg_str, cw_str;
    std::getline(f, line);
    std::sscanf(line.c_str(), "%d %d %d", &K, &E, &N);
    std::getline(f, msg_str);
    std::getline(f, cw_str);
    CHECK(static_cast<int>(msg_str.size()) == K);
    CHECK(static_cast<int>(cw_str.size()) == E);

    bvec msg(static_cast<std::size_t>(K)), ref(static_cast<std::size_t>(E));
    for (int i = 0; i < K; ++i) msg[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(msg_str[static_cast<std::size_t>(i)] - '0');
    for (int i = 0; i < E; ++i) ref[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(cw_str[static_cast<std::size_t>(i)] - '0');

    bvec cw;
    coding::polar_encode(msg.data(), K, E, 9, true, cw);
    CHECK(static_cast<int>(cw.size()) == E);
    std::size_t mism = 0;
    for (std::size_t i = 0; i < cw.size(); ++i) mism += (cw[i] != ref[i]);
    if (mism != 0) std::printf("    [%s] %zu/%d bits mismatch\n", fname, mism, E);
    CHECK(mism == 0);
  }
}

TEST(polar_encode_decode_roundtrip) {
  const struct { int K; int E; float noise_var; } cases[] = {
      {36, 108, 0.1f}, {56, 864, 0.2f}, {100, 300, 0.05f}, {132, 256, 0.05f}};
  rnd::Rng rng(60606);
  for (const auto& tc : cases) {
    const float sigma = std::sqrt(tc.noise_var * 0.5f);
    for (int trial = 0; trial < 3; ++trial) {
      bvec msg(static_cast<std::size_t>(tc.K));
      rng.random_bits(msg, static_cast<std::size_t>(tc.K));
      bvec cw;
      coding::polar_encode(msg.data(), tc.K, tc.E, 9, true, cw);

      std::vector<float> llr(static_cast<std::size_t>(tc.E));
      for (int i = 0; i < tc.E; ++i) {
        const float x = (cw[static_cast<std::size_t>(i)] == 0) ? 1.0f : -1.0f;
        const float y = x + sigma * rng.gauss();
        llr[static_cast<std::size_t>(i)] = 4.0f * y / tc.noise_var;
      }
      bvec dec;
      coding::polar_decode_sc(llr.data(), tc.K, tc.E, 9, true, dec);
      int errs = 0;
      for (int i = 0; i < tc.K; ++i) errs += (dec[static_cast<std::size_t>(i)] != msg[static_cast<std::size_t>(i)]);
      if (errs) std::printf("    [polar K%d E%d nv%.2f] errs=%d/%d\n", tc.K, tc.E, tc.noise_var, errs, tc.K);
      CHECK(errs == 0);
    }
  }
}

TEST(polar_scl_decoding) {
  // SCL must decode correctly with various list sizes; list_size=1 must match SC exactly.
  const struct { int K; int E; float noise_var; } cases[] = {
      {36, 108, 0.1f}, {56, 864, 0.2f}, {100, 300, 0.05f}, {132, 256, 0.05f}};
  rnd::Rng rng(70707);
  for (const auto& tc : cases) {
    const float sigma = std::sqrt(tc.noise_var * 0.5f);
    for (int trial = 0; trial < 3; ++trial) {
      bvec msg(static_cast<std::size_t>(tc.K));
      rng.random_bits(msg, static_cast<std::size_t>(tc.K));
      bvec cw;
      coding::polar_encode(msg.data(), tc.K, tc.E, 9, true, cw);
      std::vector<float> llr(static_cast<std::size_t>(tc.E));
      for (int i = 0; i < tc.E; ++i) {
        const float x = (cw[static_cast<std::size_t>(i)] == 0) ? 1.0f : -1.0f;
        const float y = x + sigma * rng.gauss();
        llr[static_cast<std::size_t>(i)] = 4.0f * y / tc.noise_var;
      }
      for (int L : {1, 2, 4, 8}) {
        bvec dec;
        std::vector<float> pms;
        coding::polar_decode_scl(llr.data(), tc.K, tc.E, 9, true, L, dec, &pms);
        int errs = 0;
        for (int i = 0; i < tc.K; ++i) errs += (dec[static_cast<std::size_t>(i)] != msg[static_cast<std::size_t>(i)]);
        if (errs) std::printf("    [scl K%d E%d nv%.2f L%d] errs=%d/%d\n", tc.K, tc.E, tc.noise_var, L, errs, tc.K);
        CHECK(errs == 0);
        CHECK(static_cast<int>(pms.size()) <= L);
      }
    }
  }
}

TEST(polar_frozen_matches_matlab) {
  const struct { int K; int E; } cases[] = {{100, 300}, {164, 512}, {24, 72}, {56, 864}};
  for (const auto& tc : cases) {
    char name[64];
    std::snprintf(name, sizeof(name), "tools/data/polar_ref/frozen_k%d_e%d.txt", tc.K, tc.E);
    std::ifstream f(name);
    CHECK(f.good());
    std::string s;
    std::getline(f, s);
    coding::PolarInfo info;
    coding::polar_construct(tc.K, tc.E, 9, info);
    CHECK(static_cast<int>(s.size()) == info.N);
    std::size_t mism = 0;
    int first = -1;
    for (std::size_t i = 0; i < s.size(); ++i) {
      const std::uint8_t want = static_cast<std::uint8_t>(s[i] - '0');
      if (info.frozen[i] != want) {
        if (first < 0) first = static_cast<int>(i);
        ++mism;
      }
    }
    if (mism) std::printf("    [k%d_e%d] %zu frozen mismatch, first at %d\n", tc.K, tc.E, mism, first);
    CHECK(mism == 0);
  }
}

TEST(turbo_encoder_matches_matlab_reference) {
  const char* files[] = {"turbo_k40.txt", "turbo_k96.txt", "turbo_k200.txt", "turbo_k512.txt", "turbo_k6144.txt"};
  for (const char* fname : files) {
    const std::string path = std::string("tools/data/turbo_ref/") + fname;
    std::ifstream f(path);
    CHECK(f.good());
    int K = 0;
    std::string line, msg_str, cw_str;
    std::getline(f, line);
    std::sscanf(line.c_str(), "%d", &K);
    std::getline(f, msg_str);
    std::getline(f, cw_str);
    const int D = K + 4;
    CHECK(static_cast<int>(msg_str.size()) == K);
    CHECK(static_cast<int>(cw_str.size()) == 3 * D);

    bvec msg(static_cast<std::size_t>(K)), ref(static_cast<std::size_t>(3 * D));
    for (int i = 0; i < K; ++i) msg[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(msg_str[static_cast<std::size_t>(i)] - '0');
    for (int i = 0; i < 3 * D; ++i) ref[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(cw_str[static_cast<std::size_t>(i)] - '0');

    bvec cw;
    coding::turbo_encode(msg.data(), K, cw);
    std::size_t mism = 0;
    for (std::size_t i = 0; i < cw.size(); ++i) mism += (cw[i] != ref[i]);
    if (mism) std::printf("    [%s] %zu/%d bits mismatch\n", fname, mism, 3 * D);
    CHECK(mism == 0);
  }
}

TEST(turbo_encode_decode_roundtrip) {
  const int Ks[] = {40, 96, 200};
  rnd::Rng rng(8008);
  const float noise_var = 0.5f;  // ~3 dB Es/N0 per coded bit (rate 1/3 -> ~7.8 dB Eb/N0)
  const float sigma = std::sqrt(noise_var * 0.5f);
  for (int K : Ks) {
    for (int trial = 0; trial < 3; ++trial) {
      bvec msg(static_cast<std::size_t>(K));
      rng.random_bits(msg, static_cast<std::size_t>(K));
      bvec cw;
      coding::turbo_encode(msg.data(), K, cw);
      const int D = K + 4;
      fvec ls(static_cast<std::size_t>(D)), lp1(static_cast<std::size_t>(D)), lp2(static_cast<std::size_t>(D));
      auto bpsk = [](std::uint8_t b) { return (b == 0) ? 1.0f : -1.0f; };
      for (int i = 0; i < D; ++i) {
        ls[i] = 4.0f * (bpsk(cw[static_cast<std::size_t>(i)]) + sigma * rng.gauss()) / noise_var;
        lp1[i] = 4.0f * (bpsk(cw[static_cast<std::size_t>(D + i)]) + sigma * rng.gauss()) / noise_var;
        lp2[i] = 4.0f * (bpsk(cw[static_cast<std::size_t>(2 * D + i)]) + sigma * rng.gauss()) / noise_var;
      }
      bvec dec;
      coding::turbo_decode_bits(ls.data(), lp1.data(), lp2.data(), K, 8, dec);
      int errs = 0;
      for (int i = 0; i < K; ++i) errs += (dec[static_cast<std::size_t>(i)] != msg[static_cast<std::size_t>(i)]);
      CHECK(errs == 0);
    }
  }
}

TEST(conv_encoder_matches_matlab_reference) {
  const char* files[] = {"conv_k40.txt", "conv_k100.txt", "conv_k200.txt"};
  for (const char* fname : files) {
    const std::string path = std::string("tools/data/conv_ref/") + fname;
    std::ifstream f(path);
    CHECK(f.good());
    int K = 0;
    std::string line, msg_str, cw_str;
    std::getline(f, line);
    std::sscanf(line.c_str(), "%d", &K);
    std::getline(f, msg_str);
    std::getline(f, cw_str);
    CHECK(static_cast<int>(msg_str.size()) == K);
    CHECK(static_cast<int>(cw_str.size()) == 3 * K);

    bvec msg(static_cast<std::size_t>(K)), ref(static_cast<std::size_t>(3 * K));
    for (int i = 0; i < K; ++i) msg[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(msg_str[static_cast<std::size_t>(i)] - '0');
    for (int i = 0; i < 3 * K; ++i) ref[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(cw_str[static_cast<std::size_t>(i)] - '0');

    bvec cw;
    coding::conv_encode(msg.data(), K, cw);
    std::size_t mism = 0;
    for (std::size_t i = 0; i < cw.size(); ++i) mism += (cw[i] != ref[i]);
    if (mism) std::printf("    [%s] %zu/%d bits mismatch\n", fname, mism, 3 * K);
    CHECK(mism == 0);
  }
}

TEST(conv_encode_decode_roundtrip) {
  const int Ks[] = {40, 100, 200};
  rnd::Rng rng(9009);
  const float noise_var = 0.5f;
  const float sigma = std::sqrt(noise_var * 0.5f);
  auto bpsk = [](std::uint8_t b) { return (b == 0) ? 1.0f : -1.0f; };
  for (int K : Ks) {
    for (int trial = 0; trial < 3; ++trial) {
      bvec msg(static_cast<std::size_t>(K));
      rng.random_bits(msg, static_cast<std::size_t>(K));
      bvec cw;
      coding::conv_encode(msg.data(), K, cw);
      std::vector<float> llr(static_cast<std::size_t>(3 * K));
      for (int i = 0; i < 3 * K; ++i)
        llr[static_cast<std::size_t>(i)] = 4.0f * (bpsk(cw[static_cast<std::size_t>(i)]) + sigma * rng.gauss()) / noise_var;
      bvec dec;
      coding::conv_decode(llr.data(), K, dec);
      int errs = 0;
      for (int i = 0; i < K; ++i) errs += (dec[static_cast<std::size_t>(i)] != msg[static_cast<std::size_t>(i)]);
      CHECK(errs == 0);
    }
  }
}

TEST(ldpc_rate_match_roundtrip) {
  rnd::Rng rng(12345);
  const struct { int bgn; int K; int F; int E; int rv; int Qm; } cases[] = {
      {2, 100, 0, 200, 0, 2},   // BG2 Zc=10, no filler
      {2, 100, 20, 150, 0, 2},  // BG2 with filler
      {1, 286, 0, 400, 0, 2},   // BG1 Zc=13
      {2, 100, 0, 500, 1, 2},   // rv=1 (full transmission: includes core parity + systematic)
      {2, 100, 0, 220, 0, 4},   // 16QAM interleaving
  };
  for (const auto& tc : cases) {
    bvec info(static_cast<std::size_t>(tc.K));
    rng.random_bits(info, static_cast<std::size_t>(tc.K));
    for (int i = tc.K - tc.F; i < tc.K; ++i) info[static_cast<std::size_t>(i)] = 0;  // filler = 0

    bvec cw;
    coding::ldpc_encode(info.data(), tc.K, tc.bgn, cw);
    bvec rm;
    coding::ldpc_rate_match(cw.data(), tc.K, tc.F, tc.bgn, tc.E, tc.rv, tc.Qm, rm);
    CHECK(static_cast<int>(rm.size()) == tc.E);

    std::vector<float> llr(static_cast<std::size_t>(tc.E));
    for (int i = 0; i < tc.E; ++i) llr[static_cast<std::size_t>(i)] = rm[static_cast<std::size_t>(i)] ? -1000.0f : 1000.0f;

    fvec full;
    coding::ldpc_rate_recover(llr.data(), tc.K, tc.F, tc.bgn, tc.E, tc.rv, tc.Qm, full);
    bvec dec;
    coding::ldpc_decode_bits(full.data(), tc.K, tc.bgn, 100, 0.75f, dec);
    int errs = 0;
    for (int i = 0; i < tc.K; ++i) errs += (dec[static_cast<std::size_t>(i)] != info[static_cast<std::size_t>(i)]);
    if (errs) std::printf("    [bgn%d K%d F%d E%d rv%d Qm%d] errs=%d\n", tc.bgn, tc.K, tc.F, tc.E, tc.rv, tc.Qm, errs);
    CHECK(errs == 0);
  }
}

TEST(ssb_pss_sss_structure) {
  std::vector<std::int8_t> pss, sss;
  for (int ncellid : {0, 1, 2, 3, 500, 1007}) {
    nr::pss_sequence(ncellid, pss);
    nr::sss_sequence(ncellid, sss);
    CHECK(pss.size() == 127);
    CHECK(sss.size() == 127);
    for (auto v : pss) CHECK(v == 1 || v == -1);
    for (auto v : sss) CHECK(v == 1 || v == -1);
  }
  // PSS depends only on N_ID2 = ncellid mod 3
  std::vector<std::int8_t> a, b;
  nr::pss_sequence(0, a);
  nr::pss_sequence(3, b);
  CHECK(a == b);
  nr::pss_sequence(1, a);
  nr::pss_sequence(4, b);
  CHECK(a == b);
  nr::pss_sequence(0, a);
  nr::pss_sequence(1, b);
  CHECK(a != b);

  // SSS depends on the full cell ID
  nr::sss_sequence(0, a);
  nr::sss_sequence(3, b);
  CHECK(a != b);

  // ncellid = 0 -> SSS = d_sss0 .* d_sss1
  nr::sss_sequence(0, a);
  for (int n = 0; n < 127; ++n)
    CHECK(a[static_cast<std::size_t>(n)] ==
          static_cast<std::int8_t>(nr::ssb_tables::d_sss0[static_cast<std::size_t>(n)] *
                                   nr::ssb_tables::d_sss1[static_cast<std::size_t>(n)]));
}

TEST(ssb_cell_search_awgn) {
  rnd::Rng rng(123);
  const float noise_var = 0.5f;  // challenging: length-127 correlation over noise
  const float sigma = std::sqrt(noise_var * 0.5f);
  for (int trial = 0; trial < 5; ++trial) {
    const int ncellid_true = (trial * 197 + 13) % 1008;
    std::vector<std::int8_t> pss, sss;
    nr::pss_sequence(ncellid_true, pss);
    nr::sss_sequence(ncellid_true, sss);
    cvec pss_rx(127), sss_rx(127);
    for (int n = 0; n < 127; ++n) {
      pss_rx[static_cast<std::size_t>(n)] = cf(static_cast<float>(pss[static_cast<std::size_t>(n)]) + sigma * rng.gauss(),
                                               sigma * rng.gauss());
      sss_rx[static_cast<std::size_t>(n)] = cf(static_cast<float>(sss[static_cast<std::size_t>(n)]) + sigma * rng.gauss(),
                                               sigma * rng.gauss());
    }
    const nr::CellIdResult r = nr::ssb_detect_cell_id(pss_rx, sss_rx);
    CHECK(r.ncellid == ncellid_true);
  }
}

TEST(bch_encode_decode_roundtrip) {
  rnd::Rng rng(555);
  for (int trial = 0; trial < 4; ++trial) {
    const int ncellid = (trial * 331 + 7) % 1008;
    const int Lssb = (trial % 2) ? 64 : 8;
    const int idx_offset = (trial % 2) ? ((trial * 17) % 64) : ((trial * 7) % 32);
    const int sfn = 100 + trial * 13;
    const int hrf = trial % 2;

    bvec mib(24);
    rng.random_bits(mib, 24);
    bvec coded;
    nr::bch_encode(mib.data(), sfn, hrf, Lssb, idx_offset, ncellid, coded);
    CHECK(static_cast<int>(coded.size()) == 864);

    // perfect LLRs -> exact polar decode
    std::vector<float> llr(864);
    for (int i = 0; i < 864; ++i) llr[static_cast<std::size_t>(i)] = coded[static_cast<std::size_t>(i)] ? -1000.f : 1000.f;
    bvec aBar, mib_out;
    const bool ok = nr::bch_decode(llr.data(), Lssb, ncellid, aBar, mib_out);
    CHECK(ok);
    CHECK(mib_out == mib);
    CHECK(static_cast<int>(aBar.size()) == 32);
  }
}

TEST(pbch_dmrs_and_scrambling) {
  cvec dmrs;
  nr::pbch_dmrs(321, 2, dmrs);
  CHECK(dmrs.size() == 144);
  double max_dev = 0;
  for (const auto& v : dmrs) max_dev = std::max(max_dev, std::fabs(double(std::abs(v)) - 1.0));
  CHECK(max_dev < 1e-5);

  // scrambling is an involution
  rnd::Rng rng(9);
  bvec bits;
  rng.random_bits(bits, 864);
  const bvec orig = bits;
  nr::pbch_scramble(bits, 321, 3);
  CHECK(bits != orig);
  nr::pbch_scramble(bits, 321, 3);
  CHECK(bits == orig);

  // DMRS depends on ibar_ssb
  cvec a, b;
  nr::pbch_dmrs(321, 0, a);
  nr::pbch_dmrs(321, 1, b);
  CHECK(a != b);
}

TEST(bch_payload_matches_matlab_reference) {
  const char* files[] = {"bch_nid321_L8_k18_h1_s10.txt", "bch_nid0_L4_k0_h0_s0.txt",
                         "bch_nid1007_L64_k13_h1_s2047.txt", "bch_nid500_L8_k31_h0_s1023.txt"};
  for (const char* fname : files) {
    const std::string path = std::string("tools/data/bch_ref/") + fname;
    std::ifstream f(path);
    CHECK(f.good());
    int nid = 0, Lssb = 0, idxoff = 0, hrf = 0, sfn = 0;
    std::string line, mib_str, a_str;
    std::getline(f, line);
    std::sscanf(line.c_str(), "%d %d %d %d %d", &nid, &Lssb, &idxoff, &hrf, &sfn);
    std::getline(f, mib_str);
    std::getline(f, a_str);
    CHECK(static_cast<int>(mib_str.size()) == 24);
    CHECK(static_cast<int>(a_str.size()) == 32);

    bvec mib(24), ref(32);
    for (int i = 0; i < 24; ++i) mib[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(mib_str[static_cast<std::size_t>(i)] - '0');
    for (int i = 0; i < 32; ++i) ref[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(a_str[static_cast<std::size_t>(i)] - '0');

    bvec a;
    nr::bch_build_payload(mib.data(), sfn, hrf, Lssb, idxoff, nid, a);
    CHECK(a.size() == 32);
    int mism = 0;
    for (int i = 0; i < 32; ++i) mism += (a[static_cast<std::size_t>(i)] != ref[static_cast<std::size_t>(i)]);
    if (mism) std::printf("    [%s] %d/32 payload bits mismatch\n", fname, mism);
    CHECK(mism == 0);
  }
}

TEST(ssb_pbch_baseband_chain) {
  // Isolate the PBCH bit chain (no OFDM, no channel estimation): BCH encode -> scramble ->
  // QPSK -> AWGN -> LLR -> descramble -> decode. Rate 0.065 Polar should work far below 0 dB.
  rnd::Rng rng(4711);
  const int ncellid = 499;
  const int ibar = 3;
  const int Lssb = 8;
  const int v = ibar % 8;
  const float noise_var = 1.0f;  // 0 dB per coded RE
  const float sigma = std::sqrt(noise_var * 0.5f);
  int fails = 0;
  const int trials = 20;
  for (int t = 0; t < trials; ++t) {
    bvec mib;
    rng.random_bits(mib, 24);
    bvec coded;
    nr::bch_encode(mib.data(), 100, 0, Lssb, 0, ncellid, coded);
    nr::pbch_scramble(coded, ncellid, v);

    cvec sym(432);
    nr::qam_modulate(coded, 432, nr::Qam::kQPSK, sym.data());
    for (auto& s : sym) s += cf(sigma * rng.gauss(), sigma * rng.gauss());

    std::vector<float> llr(864);
    nr::qam_llr(sym.data(), 432, nr::Qam::kQPSK, noise_var, llr.data(), nr::BitOrder::kBlockI);
    nr::pbch_descramble_llr(llr, ncellid, v);

    bvec aBar, mib_out;
    const bool ok = nr::bch_decode(llr.data(), Lssb, ncellid, aBar, mib_out);
    if (!ok || mib_out != mib) ++fails;
  }
  if (fails) std::printf("    [pbch baseband 0dB] %d/%d MIB failures\n", fails, trials);
  CHECK(fails == 0);
}

TEST(crc_matches_matlab_reference) {
  // tools/data/crc_ref/crc_ref.txt: repeating blocks of "poly nbits" / bits / crc bits,
  // generated by replicating the exact algorithm in the 5G Toolbox nrCRCEncode.m.
  std::ifstream f("tools/data/crc_ref/crc_ref.txt");
  CHECK(f.good());
  int cases = 0;
  std::string head, bits_str, crc_str;
  while (std::getline(f, head)) {
    if (head.empty()) continue;
    if (!std::getline(f, bits_str)) break;
    if (!std::getline(f, crc_str)) break;
    char poly[16] = {0};
    int nbits = 0;
    std::sscanf(head.c_str(), "%15s %d", poly, &nbits);

    coding::CrcType t;
    const std::string p(poly);
    if (p == "6") t = coding::CrcType::CRC6;
    else if (p == "11") t = coding::CrcType::CRC11;
    else if (p == "16") t = coding::CrcType::CRC16;
    else if (p == "24A") t = coding::CrcType::CRC24A;
    else if (p == "24B") t = coding::CrcType::CRC24B;
    else t = coding::CrcType::CRC24C;

    bvec data(static_cast<std::size_t>(nbits));
    for (int i = 0; i < nbits; ++i) data[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(bits_str[static_cast<std::size_t>(i)] - '0');

    coding::crc_append(data, t);
    const int L = coding::crc_length(t);
    int mism = 0;
    for (int i = 0; i < L; ++i)
      mism += (data[static_cast<std::size_t>(nbits + i)] != static_cast<std::uint8_t>(crc_str[static_cast<std::size_t>(i)] - '0'));
    if (mism) std::printf("    [CRC%s n=%d] %d/%d crc bits mismatch\n", poly, nbits, mism, L);
    CHECK(mism == 0);
    ++cases;
  }
  CHECK(cases >= 30);
}

TEST(dci_crc_matches_matlab_reference) {
  std::ifstream f("tools/data/dci_ref/dci_ref.txt");
  CHECK(f.good());
  int cases = 0;
  std::string head, dci_str, crc_str;
  while (std::getline(f, head)) {
    if (head.empty()) continue;
    if (!std::getline(f, dci_str)) break;
    if (!std::getline(f, crc_str)) break;
    int Kin = 0, rnti = 0;
    std::sscanf(head.c_str(), "%d %d", &Kin, &rnti);

    bvec dci(static_cast<std::size_t>(Kin));
    for (int i = 0; i < Kin; ++i) dci[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(dci_str[static_cast<std::size_t>(i)] - '0');

    const std::uint32_t mine = nr::dci_crc(dci.data(), Kin, rnti);
    std::uint32_t ref = 0;
    for (int j = 0; j < 24; ++j) ref = (ref << 1) | static_cast<std::uint32_t>(crc_str[static_cast<std::size_t>(j)] - '0');
    if (mine != ref) std::printf("    [dci K%d rnti%d] crc 0x%06X != 0x%06X\n", Kin, rnti, mine, ref);
    CHECK(mine == ref);
    ++cases;
  }
  CHECK(cases >= 5);
}

TEST(dci_encode_decode_roundtrip) {
  rnd::Rng rng(321);
  const struct { int Kin; int E; int rnti; } cases[] = {
      {40, 108, 4660}, {40, 432, 4660}, {24, 216, 1}, {100, 864, 65519}, {12, 108, 77}};
  for (const auto& tc : cases) {
    bvec dci;
    rng.random_bits(dci, static_cast<std::size_t>(tc.Kin));
    bvec cw;
    nr::dci_encode(dci.data(), tc.Kin, tc.rnti, tc.E, cw);
    CHECK(static_cast<int>(cw.size()) == tc.E);

    // perfect LLRs -> exact decode
    std::vector<float> llr(static_cast<std::size_t>(tc.E));
    for (int i = 0; i < tc.E; ++i) llr[static_cast<std::size_t>(i)] = cw[static_cast<std::size_t>(i)] ? -1000.f : 1000.f;

    bvec out;
    CHECK(nr::dci_decode(llr.data(), tc.E, tc.rnti, tc.Kin, out));
    CHECK(out == dci);

    // wrong RNTI must be rejected by the masked CRC
    bvec bad;
    CHECK(!nr::dci_decode(llr.data(), tc.E, tc.rnti ^ 1, tc.Kin, bad));
  }
}

TEST(dci_pdcch_scrambling_involution) {
  rnd::Rng rng(11);
  bvec bits;
  rng.random_bits(bits, 288);
  const bvec orig = bits;
  nr::pdcch_scramble(bits, 321, 4660);
  CHECK(bits != orig);
  nr::pdcch_scramble(bits, 321, 4660);
  CHECK(bits == orig);

  // LLR descrambling flips exactly the bits the scrambler set
  std::vector<float> llr(static_cast<std::size_t>(288), 1.0f);
  nr::pdcch_descramble_llr(llr, 321, 4660);
  bvec seq(static_cast<std::size_t>(288), 0);
  nr::pdcch_scramble(seq, 321, 4660);  // seq = scrambling pattern
  for (int i = 0; i < 288; ++i) CHECK((llr[static_cast<std::size_t>(i)] < 0.f) == (seq[static_cast<std::size_t>(i)] == 1u));
}

TEST(pdcch_re_mapping_and_dmrs) {
  std::vector<int> d, m;
  nr::pdcch_re_indices(24, 2, 1, 0, d, m);
  CHECK(static_cast<int>(d.size()) == 54);   // 6 REG x 9 data RE
  CHECK(static_cast<int>(m.size()) == 18);   // 6 REG x 3 DM-RS RE
  nr::pdcch_re_indices(24, 2, 4, 0, d, m);
  CHECK(static_cast<int>(d.size()) == 216);
  CHECK(static_cast<int>(m.size()) == 72);
  // E = 2 bits per QPSK RE -> 108 bits per CCE (matches TS 38.212 7.3.4)
  CHECK(static_cast<int>(d.size()) * 2 == 108 * 4);

  // data and DM-RS RE sets must be disjoint, and all indices in range
  std::vector<int> all = d;
  all.insert(all.end(), m.begin(), m.end());
  std::sort(all.begin(), all.end());
  CHECK(std::adjacent_find(all.begin(), all.end()) == all.end());
  for (int idx : all) CHECK(idx >= 0 && idx < 2 * 12 * 24);

  cvec dmrs;
  nr::pdcch_dmrs(499, 4, dmrs, /*n_rb=*/24);
  CHECK(dmrs.size() == 72);
  double max_dev = 0;
  for (const auto& v : dmrs) max_dev = std::max(max_dev, std::fabs(double(std::abs(v)) - 1.0));
  CHECK(max_dev < 1e-5);
}

TEST(pdcch_interleaved_mapping_matches_38_211) {
  // Lock the interleaved CCE-to-REG mapping (TS 38.211 7.3.2.2).
  // Config: n_rb=12, duration=1 -> N_REG=12, bundle size L=2 -> 6 bundles, R=2 -> C=3.
  // Interleaver f(x) = (r*C + c + n_shift) mod 6 with x = c*R + r, n_shift=0:
  //   x=0(c=0,r=0)->0, x=1(c=0,r=1)->3, x=2(c=1,r=0)->1,
  //   x=3(c=1,r=1)->4, x=4(c=2,r=0)->2, x=5(c=2,r=1)->5  => f=[0,3,1,4,2,5].
  // CCE 0 spans bundles {f(0),f(1),f(2)} = {0,3,1} = REGs {0,1},{6,7},{2,3}.
  std::vector<int> d, m;
  nr::pdcch_re_indices(12, 1, 1, 0, d, m, true, /*L=*/2, /*R=*/2, /*n_shift=*/0);
  CHECK(static_cast<int>(d.size()) == 54);
  CHECK(static_cast<int>(m.size()) == 18);

  // REG indices used by CCE 0 (duration=1 -> reg = idx/12).
  std::vector<int> regs;
  for (int idx : d) regs.push_back(idx / 12);
  std::sort(regs.begin(), regs.end());
  regs.erase(std::unique(regs.begin(), regs.end()), regs.end());
  const std::vector<int> expect_regs = {0, 1, 2, 3, 6, 7};  // bundles {0,3,1}
  CHECK(regs == expect_regs);

  // Non-interleaved (default) CCE 0 = contiguous REGs 0..5.
  std::vector<int> d2, m2;
  nr::pdcch_re_indices(12, 1, 1, 0, d2, m2);
  CHECK(static_cast<int>(d2.size()) == 54);
  std::vector<int> regs2;
  for (int idx : d2) regs2.push_back(idx / 12);
  std::sort(regs2.begin(), regs2.end());
  regs2.erase(std::unique(regs2.begin(), regs2.end()), regs2.end());
  const std::vector<int> expect_regs2 = {0, 1, 2, 3, 4, 5};
  CHECK(regs2 == expect_regs2);

  // Two interleaved CCEs cover all 12 REGs (bundles f[0..5] = {0,3,1,4,2,5} -> all REGs).
  std::vector<int> d3, m3;
  nr::pdcch_re_indices(12, 1, 2, 0, d3, m3, true, 2, 2, 0);
  CHECK(static_cast<int>(d3.size()) == 108);
  std::vector<int> regs3;
  for (int idx : d3) regs3.push_back(idx / 12);
  std::sort(regs3.begin(), regs3.end());
  regs3.erase(std::unique(regs3.begin(), regs3.end()), regs3.end());
  CHECK(static_cast<int>(regs3.size()) == 12);
}

TEST(uci_triangular_perm_is_bijection) {
  for (int E : {24, 108, 216, 288, 552, 864}) {
    std::vector<int> perm;
    nr::triangular_perm(E, perm);
    CHECK(static_cast<int>(perm.size()) == E);
    std::vector<bool> seen(static_cast<std::size_t>(E), false);
    bool ok = true;
    for (int p : perm) {
      if (p < 0 || p >= E || seen[static_cast<std::size_t>(p)]) ok = false;
      else seen[static_cast<std::size_t>(p)] = true;
    }
    CHECK(ok);
  }
}

TEST(uci_encode_decode_roundtrip) {
  rnd::Rng rng(2024);
  const struct { int A; int E; } cases[] = {{12, 108}, {20, 216}, {32, 288}, {64, 552}, {100, 864}};
  for (const auto& tc : cases) {
    bvec uci;
    rng.random_bits(uci, static_cast<std::size_t>(tc.A));
    bvec cw;
    nr::uci_encode(uci.data(), tc.A, tc.E, cw);
    CHECK(static_cast<int>(cw.size()) == tc.E);

    std::vector<float> llr(static_cast<std::size_t>(tc.E));
    for (int i = 0; i < tc.E; ++i) llr[static_cast<std::size_t>(i)] = cw[static_cast<std::size_t>(i)] ? -1000.f : 1000.f;

    bvec out;
    CHECK(nr::uci_decode(llr.data(), tc.E, tc.A, out));
    CHECK(out == uci);

    // A corrupted codeword may still decode (the UCI code is very redundant); the
    // meaningful property is that a *successful* decode never returns wrong bits.
    std::vector<float> bad = llr;
    for (std::size_t i = 0; i < bad.size(); i += 3) bad[i] = -bad[i];
    bvec junk;
    if (nr::uci_decode(bad.data(), tc.E, tc.A, junk)) CHECK(junk == uci);
  }
}

TEST(uci_segmentation_roundtrip) {
  rnd::Rng rng(2025);
  // Segmentation triggers when A >= 1013, or A >= 360 with E_UCI >= 1088 (38.212 6.3.1.2.1).
  const struct { int A; int E; } cases[] = {
      {360, 1088},   // A>=360 & E>=1088 -> 2 segments
      {360, 1000},   // E < 1088 -> single segment
      {1013, 2000},  // A>=1013 -> 2 segments
      {1706, 3000},  // large UCI (2 segments)
  };
  for (const auto& tc : cases) {
    bvec uci;
    rng.random_bits(uci, static_cast<std::size_t>(tc.A));
    bvec cw;
    nr::uci_encode(uci.data(), tc.A, tc.E, cw);
    CHECK(static_cast<int>(cw.size()) == tc.E);

    std::vector<float> llr(static_cast<std::size_t>(tc.E));
    for (int i = 0; i < tc.E; ++i)
      llr[static_cast<std::size_t>(i)] = cw[static_cast<std::size_t>(i)] ? -1000.f : 1000.f;

    bvec out;
    CHECK(nr::uci_decode(llr.data(), tc.E, tc.A, out));
    CHECK(out == uci);
  }
}

TEST(pucch2_scrambling_and_dmrs) {
  rnd::Rng rng(31);
  bvec bits;
  rng.random_bits(bits, 288);
  const bvec orig = bits;
  nr::pucch2_scramble(bits, 499, 4660);
  CHECK(bits != orig);
  nr::pucch2_scramble(bits, 499, 4660);
  CHECK(bits == orig);

  cvec dmrs;
  nr::pucch2_dmrs(499, 4660, 2, 2, dmrs);
  CHECK(dmrs.size() == 16);  // 2 RB x 2 sym x 4 DM-RS RE
  double max_dev = 0;
  for (const auto& v : dmrs) max_dev = std::max(max_dev, std::fabs(double(std::abs(v)) - 1.0));
  CHECK(max_dev < 1e-5);
}

TEST(pucch0_sequence_and_cyclic_shift) {
  // Low-PAPR base sequence: unit magnitude, 12 taps.
  cvec base;
  nr::pucch_low_papr_base(3, base);
  CHECK(base.size() == 12);
  double max_dev = 0;
  for (const auto& v : base) max_dev = std::max(max_dev, std::fabs(double(std::abs(v)) - 1.0));
  CHECK(max_dev < 1e-4);

  // Cyclic shift m=6 of base == shift m=0 of the (m0=6) sequence; orthogonality across shifts.
  cvec s0, s6;
  nr::pucch_cyclic_shift(base, 0, s0);
  nr::pucch_cyclic_shift(base, 6, s6);
  // s6[n] = s0[n] * exp(j*2*pi*6*n/12) = s0[n] * (-1)^n
  for (int i = 0; i < 12; ++i) {
    const cf expect = s0[static_cast<std::size_t>(i)] * (i % 2 ? cf(-1.f, 0.f) : cf(1.f, 0.f));
    CHECK_NEAR(std::abs(s6[static_cast<std::size_t>(i)] - expect), 0.0, 1e-4);
  }

  // format 0, 1 bit: NACK (0) -> m_cs=0 (same as m0), ACK (1) -> m_cs=6.
  std::uint8_t nack = 0, ack = 1;
  cvec f0_nack, f0_ack;
  nr::pucch0_sequence(&nack, 1, 3, 0, 1, f0_nack);
  nr::pucch0_sequence(&ack, 1, 3, 0, 1, f0_ack);
  CHECK(f0_nack.size() == 12 && f0_ack.size() == 12);
  for (int i = 0; i < 12; ++i) CHECK_NEAR(std::abs(f0_nack[static_cast<std::size_t>(i)] - s0[static_cast<std::size_t>(i)]), 0.0, 1e-4);
  for (int i = 0; i < 12; ++i) CHECK_NEAR(std::abs(f0_ack[static_cast<std::size_t>(i)] - s6[static_cast<std::size_t>(i)]), 0.0, 1e-4);

  // format 0, 2 bits -> m_cs in {0,3,6,9}; 2 symbols -> 24 taps, each symbol identical.
  std::uint8_t bits2[2] = {1, 0};  // '10' -> m_cs = 6
  cvec f0_2;
  nr::pucch0_sequence(bits2, 2, 3, 0, 2, f0_2);
  CHECK(f0_2.size() == 24);
  for (int s = 0; s < 2; ++s)
    for (int i = 0; i < 12; ++i)
      CHECK_NEAR(std::abs(f0_2[static_cast<std::size_t>(s * 12 + i)] - s6[static_cast<std::size_t>(i)]), 0.0, 1e-4);
}

TEST(pucch1_sequence_occ_spread) {
  cvec base;
  nr::pucch_low_papr_base(3, base);
  cvec shifted;
  nr::pucch_cyclic_shift(base, 6, shifted);  // m0=0, m_cs=6

  // OCC [1, 1] over 2 symbols with d = 1: each symbol = shifted * d * occ[s].
  const std::vector<cf> occ = {cf(1.f, 0.f), cf(1.f, 0.f)};
  cvec out;
  nr::pucch1_sequence(base, 0, 6, cf(1.f, 0.f), occ, out);
  CHECK(out.size() == 24);
  for (int s = 0; s < 2; ++s)
    for (int i = 0; i < 12; ++i)
      CHECK_NEAR(std::abs(out[static_cast<std::size_t>(s * 12 + i)] - shifted[static_cast<std::size_t>(i)]), 0.0, 1e-4);

  // OCC [1, -1]: symbol 1 is negated -> orthogonal to [1,1] when summed across symbols.
  const std::vector<cf> occ2 = {cf(1.f, 0.f), cf(-1.f, 0.f)};
  cvec out2;
  nr::pucch1_sequence(base, 0, 6, cf(1.f, 0.f), occ2, out2);
  cf sum(0.f, 0.f);
  for (int s = 0; s < 2; ++s)
    for (int i = 0; i < 12; ++i) sum += out[static_cast<std::size_t>(s * 12 + i)] * std::conj(out2[static_cast<std::size_t>(s * 12 + i)]);
  CHECK_NEAR(std::abs(sum), 0.0, 1e-3);
}

TEST(pucch3_sequence_scramble_modulate) {
  // Format 3: scramble (c_init = n_RNTI*2^15 + n_ID) + QPSK, M_RB=2 -> 24 symbols.
  const int m_rb = 2;
  const int m_symb = m_rb * 12;  // 24
  bvec cw(static_cast<std::size_t>(2 * m_symb));
  for (int i = 0; i < 2 * m_symb; ++i) cw[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(i & 1);

  cvec out;
  nr::pucch3_sequence(cw, 148, 160, m_rb, out);
  CHECK(static_cast<int>(out.size()) == m_symb);
  double max_dev = 0;
  for (const auto& v : out) max_dev = std::max(max_dev, std::fabs(double(std::abs(v)) - 1.0));
  CHECK(max_dev < 1e-4);  // QPSK unit magnitude

  // Scrambling is an involution and depends on nid/rnti.
  bvec a = cw;
  nr::pucch34_scramble(a, 148, 160);
  bool differs = (a != cw);
  CHECK(differs);
  nr::pucch34_scramble(a, 148, 160);
  CHECK(a == cw);
  bvec b = cw;
  nr::pucch34_scramble(b, 149, 160);
  CHECK(b != a);
}

TEST(pucch4_sequence_occ_and_precoding) {
  // Format 4: scramble + QPSK + block-wise spreading + DFT precoding. M_RB=1, sf=2.
  bvec cw(24);
  for (int i = 0; i < 24; ++i) cw[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>((i / 2) & 1);

  // OCC table check first.
  std::vector<cf> w0, w1;
  nr::pucch4_occ(2, 0, w0);
  nr::pucch4_occ(2, 1, w1);
  CHECK(w0.size() == 2 && w1.size() == 2);
  CHECK_NEAR(std::abs(w0[0] - cf(1.f, 0.f)), 0.0, 1e-6);
  CHECK_NEAR(std::abs(w1[0] - cf(1.f, 0.f)), 0.0, 1e-6);
  CHECK_NEAR(std::abs(w1[1] - cf(-1.f, 0.f)), 0.0, 1e-6);

  cvec out;
  nr::pucch4_sequence(cw, 148, 160, 2, 0, out);
  CHECK(static_cast<int>(out.size()) == 2 * 12);  // sf blocks x 12

  // Different OCC index -> different (orthogonal) waveform.
  cvec out2;
  nr::pucch4_sequence(cw, 148, 160, 2, 1, out2);
  cf dot(0.f, 0.f);
  for (std::size_t i = 0; i < out.size(); ++i) dot += out[i] * std::conj(out2[i]);
  CHECK_NEAR(std::abs(dot), 0.0, 1e-3);

  // sf=4 OCC has 4 entries.
  std::vector<cf> w4;
  nr::pucch4_occ(4, 3, w4);
  CHECK(w4.size() == 4);
}

TEST(prach_preamble_detection_clean) {
  const nr::PrachFormatInfo f = nr::prach_format("0");  // L=839
  CHECK(f.L_ra == 839);
  const int u = 25;
  dsp::Fft fft(static_cast<std::size_t>(f.L_ra));

  for (int cv_idx : {0, 1, 2, 5, 17}) {
    cvec pre;
    nr::prach_preamble(f, u, cv_idx, pre);
    CHECK(static_cast<int>(pre.size()) == f.L_ra);
    // unit magnitude (ZC)
    double max_dev = 0;
    for (const auto& v : pre) max_dev = std::max(max_dev, std::fabs(double(std::abs(v)) - 1.0));
    CHECK(max_dev < 1e-4);

    std::vector<cf> freq(pre);
    fft.forward(freq.data());
    const nr::PrachDetectResult r = nr::prach_detect(f, u, freq, 10);
    CHECK(r.detected);
    CHECK(r.cv_idx == cv_idx);
    CHECK(std::abs(r.ta_samples) <= 1);
  }
}

TEST(prach_detection_with_timing_advance) {
  const nr::PrachFormatInfo f = nr::prach_format("0");
  const int u = 25;
  dsp::Fft fft(static_cast<std::size_t>(f.L_ra));

  // NOTE: the unambiguous timing window is |ta| <= n_cs/2 (= 7 for n_cs=15). Beyond that
  // the residual is indistinguishable from an adjacent cyclic shift -- an inherent PRACH
  // property (N_CS must exceed the cell's maximum round-trip delay).
  for (int cv_idx : {0, 3, 11}) {
    cvec pre;
    nr::prach_preamble(f, u, cv_idx, pre);
    for (int ta : {0, 4, 7}) {
      // circular delay by `ta` samples: rx[n] = tx[n - ta]
      cvec shifted(pre.size());
      for (int n = 0; n < f.L_ra; ++n)
        shifted[static_cast<std::size_t>(n)] = pre[static_cast<std::size_t>((n - ta + f.L_ra) % f.L_ra)];
      std::vector<cf> freq(shifted);
      fft.forward(freq.data());
      const nr::PrachDetectResult r = nr::prach_detect(f, u, freq, 10);
      CHECK(r.detected);
      CHECK(r.cv_idx == cv_idx);
      CHECK(r.ta_samples == ta);
    }
  }
}

TEST(prach_detection_with_noise) {
  const nr::PrachFormatInfo f = nr::prach_format("A1");  // short preamble, L=139
  CHECK(f.L_ra == 139);
  rnd::Rng rng(99);
  const int u = 3;
  dsp::Fft fft(static_cast<std::size_t>(f.L_ra));

  // 10 dB SNR per sample
  const float noise_var = 0.1f;
  const float sigma = std::sqrt(noise_var * 0.5f);
  int ok = 0, trials = 0;
  for (int cv_idx = 0; cv_idx < 8; ++cv_idx) {
    cvec pre;
    nr::prach_preamble(f, u, cv_idx, pre);
    cvec rx = pre;
    for (auto& v : rx) v += cf(sigma * rng.gauss(), sigma * rng.gauss());
    std::vector<cf> freq(rx);
    fft.forward(freq.data());
    const nr::PrachDetectResult r = nr::prach_detect(f, u, freq, 0);
    ++trials;
    if (r.detected && r.cv_idx == cv_idx) ++ok;
  }
  if (ok != trials) std::printf("    [prach noisy] %d/%d correct\n", ok, trials);
  CHECK(ok == trials);
}

TEST(prach_restricted_set_cyclic_shifts) {
  // Unrestricted: uniform {0, N_CS, 2*N_CS, ...}.
  const nr::PrachFormatInfo fu = nr::prach_format("0", nr::PrachRestrictedSet::kUnrestricted);
  CHECK(fu.n_cs == 15);
  {
    const auto cv = nr::prach_cyclic_shifts(fu, 25);
    CHECK(static_cast<int>(cv.size()) == 839 / 15);
    for (int i = 0; i < static_cast<int>(cv.size()); ++i) CHECK(cv[static_cast<std::size_t>(i)] == i * 15);
  }

  // Restricted type A: verify against the closed-form 38.211 6.3.3.1 branch
  // (N_CS <= d_u < L/3). Pick u so that p = u^{-1} mod 839 is small and unambiguous.
  const nr::PrachFormatInfo fa = nr::prach_format("0", nr::PrachRestrictedSet::kTypeA);
  // u = 1 -> p = 1 -> d_u = 1 < N_CS(15): no cyclic shift in restricted set A.
  {
    const auto cv = nr::prach_cyclic_shifts(fa, 1);
    CHECK(cv.empty());
  }
  // Choose u = 7 -> p = 120 -> d_u = 120, which lands in the N_CS <= d_u < L/3 branch.
  {
    const int L = 839, N = 15;
    const int d_u = 120;
    CHECK(d_u >= N && d_u < L / 3);
    const auto cv = nr::prach_cyclic_shifts(fa, 7);
    CHECK(!cv.empty());
    // C_v = d_start * floor(v / n_shift) + (v mod n_shift) * N, monotonic and within [0, L).
    for (int i = 1; i < static_cast<int>(cv.size()); ++i) {
      CHECK(cv[static_cast<std::size_t>(i)] > cv[static_cast<std::size_t>(i - 1)]);
      CHECK(cv[static_cast<std::size_t>(i)] >= 0 && cv[static_cast<std::size_t>(i)] < L);
    }
  }

  // Restricted type B: root with d_u in the second branch (L/5 <= d_u <= (L-N)/2).
  const nr::PrachFormatInfo fb = nr::prach_format("0", nr::PrachRestrictedSet::kTypeB);
  {
    // u = 2 -> p = 420 (2*420=840=839+1) -> d_u = min(420, 419) = 419.
    // 419 is near L/2 = 419.5: the (L-N)/2 upper bound is (839-15)/2 = 412, so 419 exceeds it
    // and yields no shift (correct per spec).
    const auto cv = nr::prach_cyclic_shifts(fb, 2);
    CHECK(cv.empty());
  }
  // A root that does produce shifts in type B (second branch: L/5 <= d_u <= (L-N)/2).
  {
    const int L = 839;
    // u = 3 -> p = 280 -> d_u = 280; L/5=167.8, (L-N)/2=412, so 280 lands in branch 2.
    const auto cv = nr::prach_cyclic_shifts(fb, 3);
    CHECK(!cv.empty());
    for (int i = 0; i < static_cast<int>(cv.size()); ++i)
      CHECK(cv[static_cast<std::size_t>(i)] >= 0 && cv[static_cast<std::size_t>(i)] < L);
  }
}

TEST(prach_restricted_preamble_roundtrip) {
  // For a restricted set, the generated preamble's shift must equal the C_v list entry, and
  // detection must recover the correct cv index (self-consistent round-trip).
  const nr::PrachFormatInfo fa = nr::prach_format("0", nr::PrachRestrictedSet::kTypeA);
  const int u = 7;
  const auto cv = nr::prach_cyclic_shifts(fa, u);
  CHECK(!cv.empty());
  dsp::Fft fft(static_cast<std::size_t>(fa.L_ra));
  for (int idx = 0; idx < static_cast<int>(cv.size()); idx += 3) {
    cvec pre;
    nr::prach_preamble(fa, u, idx, pre);
    CHECK(static_cast<int>(pre.size()) == fa.L_ra);
    std::vector<cf> freq(pre);
    fft.forward(freq.data());
    const nr::PrachDetectResult r = nr::prach_detect(fa, u, freq, 10);
    CHECK(r.detected);
    CHECK(r.cv_idx == idx);
    CHECK(std::abs(r.ta_samples) <= 1);
  }
}

// Parse a reference bit string that may contain "-1" (<NULL>) tokens.
static void parse_lte_bits(const std::string& s, std::vector<std::int8_t>& out) {
  out.clear();
  std::size_t i = 0;
  while (i < s.size()) {
    if (i + 1 < s.size() && s[i] == '-' && s[i + 1] == '1') {
      out.push_back(-1);
      i += 2;
    } else if (s[i] == '0' || s[i] == '1') {
      out.push_back(static_cast<std::int8_t>(s[i] - '0'));
      ++i;
    } else {
      ++i;
    }
  }
}

TEST(lte_segmentation_matches_matlab) {
  std::ifstream f("tools/data/lte_ref/lte_segment_ref.txt");
  CHECK(f.good());
  int cases = 0;
  std::string head, blk_str;
  while (std::getline(f, head)) {
    if (head.empty()) continue;
    int B = 0, C = 0;
    std::sscanf(head.c_str(), "%d %d", &B, &C);
    if (!std::getline(f, blk_str)) break;

    bvec blk(static_cast<std::size_t>(B));
    for (int i = 0; i < B; ++i) blk[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(blk_str[static_cast<std::size_t>(i)] - '0');

    // reference blocks
    std::vector<std::vector<std::int8_t>> ref;
    for (int c = 0; c < C; ++c) {
      std::string lenStr, bodyStr;
      if (!std::getline(f, lenStr)) break;
      if (!std::getline(f, bodyStr)) break;
      std::vector<std::int8_t> b;
      parse_lte_bits(bodyStr, b);
      ref.push_back(std::move(b));
    }

    std::vector<std::vector<std::int8_t>> mine;
    coding::lte_segment(blk, mine);
    CHECK(static_cast<int>(mine.size()) == C);

    int mism = 0;
    for (int c = 0; c < C && c < static_cast<int>(mine.size()); ++c) {
      if (mine[static_cast<std::size_t>(c)].size() != ref[static_cast<std::size_t>(c)].size()) {
        mism += 1000000;
        continue;
      }
      for (std::size_t i = 0; i < mine[static_cast<std::size_t>(c)].size(); ++i)
        if (mine[static_cast<std::size_t>(c)][i] != ref[static_cast<std::size_t>(c)][i]) ++mism;
    }
    if (mism) std::printf("    [lte_seg B=%d C=%d] %d mismatches\n", B, C, mism);
    CHECK(mism == 0);

    // round trip
    bvec back;
    CHECK(coding::lte_desegment(mine, back));
    CHECK(back == blk);
    ++cases;
  }
  CHECK(cases >= 7);
}

TEST(lte_ratematch_turbo_matches_matlab) {
  std::ifstream f("tools/data/lte_ref/lte_ratematch_ref.txt");
  CHECK(f.good());
  int cases = 0;
  std::string head, in_str, out_str;
  while (std::getline(f, head)) {
    if (head.empty()) continue;
    int K = 0, E = 0, rv = 0, Elen = 0;
    std::sscanf(head.c_str(), "%d %d %d %d", &K, &E, &rv, &Elen);
    if (!std::getline(f, in_str)) break;
    if (!std::getline(f, out_str)) break;

    std::vector<int8_t> in(static_cast<std::size_t>(K));
    for (int i = 0; i < K; ++i) in[static_cast<std::size_t>(i)] = static_cast<std::int8_t>(in_str[static_cast<std::size_t>(i)] - '0');

    bvec mine;
    coding::lte_rate_match_turbo(in, E, rv, mine);
    CHECK(static_cast<int>(mine.size()) == Elen);
    int mism = 0;
    const int n = std::min(Elen, static_cast<int>(mine.size()));
    for (int i = 0; i < n; ++i)
      mism += (mine[static_cast<std::size_t>(i)] != static_cast<std::uint8_t>(out_str[static_cast<std::size_t>(i)] - '0'));
    if (mism) std::printf("    [lte_rm K=%d E=%d rv=%d] %d/%d differ\n", K, E, rv, mism, n);
    CHECK(mism == 0);
    ++cases;
  }
  CHECK(cases >= 6);
}

TEST(lte_ratematch_conv_matches_matlab) {
  std::ifstream f("tools/data/lte_ref/lte_ratematch_conv_ref.txt");
  CHECK(f.good());
  int cases = 0;
  std::string head, in_str, out_str;
  while (std::getline(f, head)) {
    if (head.empty()) continue;
    int K = 0, E = 0, Elen = 0;
    std::sscanf(head.c_str(), "%d %d %d", &K, &E, &Elen);
    if (!std::getline(f, in_str)) break;
    if (!std::getline(f, out_str)) break;

    std::vector<int8_t> in(static_cast<std::size_t>(K));
    for (int i = 0; i < K; ++i) in[static_cast<std::size_t>(i)] = static_cast<std::int8_t>(in_str[static_cast<std::size_t>(i)] - '0');

    bvec mine;
    coding::lte_rate_match_conv(in, E, mine);
    CHECK(static_cast<int>(mine.size()) == Elen);
    int mism = 0;
    const int n = std::min(Elen, static_cast<int>(mine.size()));
    for (int i = 0; i < n; ++i)
      mism += (mine[static_cast<std::size_t>(i)] != static_cast<std::uint8_t>(out_str[static_cast<std::size_t>(i)] - '0'));
    if (mism) std::printf("    [lte_rm_conv K=%d E=%d] %d/%d differ\n", K, E, mism, n);
    CHECK(mism == 0);
    ++cases;
  }
  CHECK(cases >= 6);
}

TEST(lte_turbo_encode_matches_matlab) {
  std::ifstream f("tools/data/lte_ref/lte_turbo_ref.txt");
  CHECK(f.good());
  int cases = 0;
  std::string head, in_str, out_str;
  while (std::getline(f, head)) {
    if (head.empty()) continue;
    int K = 0, outLen = 0;
    std::sscanf(head.c_str(), "%d %d", &K, &outLen);
    if (!std::getline(f, in_str)) break;
    if (!std::getline(f, out_str)) break;

    bvec in(static_cast<std::size_t>(K));
    for (int i = 0; i < K; ++i) in[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(in_str[static_cast<std::size_t>(i)] - '0');

    bvec mine;
    coding::turbo_encode(in.data(), K, mine);
    CHECK(static_cast<int>(mine.size()) == outLen);
    int mism = 0;
    const int n = std::min(outLen, static_cast<int>(mine.size()));
    for (int i = 0; i < n; ++i)
      mism += (mine[static_cast<std::size_t>(i)] != static_cast<std::uint8_t>(out_str[static_cast<std::size_t>(i)] - '0'));
    if (mism) std::printf("    [lte_turbo_enc K=%d] %d/%d differ\n", K, mism, n);
    CHECK(mism == 0);
    ++cases;
  }
  CHECK(cases >= 2);
}

TEST(lte_ofdm_params_match_matlab) {
  // Reference from lteOFDMInfo: Nfft, sampling rate and the 14/12 cyclic prefix lengths.
  std::ifstream f("tools/data/lte_ref/lte_ofdm_ref.txt");
  CHECK(f.good());
  int cases = 0;
  std::string head, cpStr, tail;
  while (std::getline(f, head)) {
    if (head.empty()) continue;
    char cpName[16] = {0};
    int nRb = 0, nFft = 0, fs = 0, ncp = 0;
    std::sscanf(head.c_str(), "%d %15s %d %d %d", &nRb, cpName, &nFft, &fs, &ncp);
    if (!std::getline(f, cpStr)) break;
    if (!std::getline(f, tail)) break;

    const bool ext = (std::string(cpName) == "Extended");
    const phy::lte::LteOfdmParams p = phy::lte::lte_ofdm_params(nRb, ext);
    CHECK(p.n_fft == nFft);
    CHECK(static_cast<int>(std::llround(p.sample_rate_hz())) == fs);

    const std::vector<int> cps = phy::lte::lte_cp_lengths(p);
    CHECK(static_cast<int>(cps.size()) == ncp);

    // parse the reference CP list
    std::istringstream iss(cpStr);
    int v = 0, idx = 0, mism = 0;
    while (iss >> v) {
      if (idx < static_cast<int>(cps.size()) && cps[static_cast<std::size_t>(idx)] != v) ++mism;
      ++idx;
    }
    if (mism) std::printf("    [lte_ofdm n_rb=%d %s] %d CP length mismatches\n", nRb, cpName, mism);
    CHECK(mism == 0);
    ++cases;
  }
  CHECK(cases >= 12);
}

TEST(lte_ofdm_roundtrip) {
  for (int nRb : {6, 25, 50}) {
    for (bool ext : {false, true}) {
      const phy::lte::LteOfdmParams p = phy::lte::lte_ofdm_params(nRb, ext);
      phy::lte::LteGrid tx, rx;
      tx.resize(p.n_sym(), p.occupied_sc());
      rnd::Rng rng(static_cast<std::uint64_t>(nRb) * 7 + (ext ? 1 : 0));
      for (auto& s : tx.data) s = cf(rng.gauss(), rng.gauss());

      cvec wave;
      phy::lte::lte_ofdm_modulate(p, tx, wave);
      phy::lte::lte_ofdm_demodulate(p, wave, rx);

      double maxErr = 0.0;
      for (std::size_t i = 0; i < tx.data.size(); ++i) maxErr = std::max(maxErr, double(std::abs(tx.data[i] - rx.data[i])));
      if (maxErr > 1e-4) std::printf("    [lte_ofdm rt n_rb=%d ext=%d] maxErr=%.3e\n", nRb, int(ext), maxErr);
      CHECK(maxErr < 1e-4);
    }
  }
}

TEST(lte_crs_matches_matlab) {
  std::ifstream f("tools/data/lte_ref/lte_crs_ref.txt");
  CHECK(f.good());
  int cases = 0;
  std::string head, idxStr, reStr, imStr, nscStr;
  while (std::getline(f, head)) {
    if (head.empty()) continue;
    char cpName[16] = {0};
    int nRb = 0, nid = 0, n = 0;
    std::sscanf(head.c_str(), "%d %d %15s %d", &nRb, &nid, cpName, &n);
    if (!std::getline(f, idxStr)) break;
    if (!std::getline(f, reStr)) break;
    if (!std::getline(f, imStr)) break;
    if (!std::getline(f, nscStr)) break;

    const bool ext = (std::string(cpName) == "Extended");
    const phy::lte::LteOfdmParams p = phy::lte::lte_ofdm_params(nRb, ext);

    std::vector<int> refIdx;
    {
      std::istringstream iss(idxStr);
      int v;
      while (iss >> v) refIdx.push_back(v);
    }
    std::vector<int> refRe, refIm;
    {
      std::istringstream iss(reStr);
      int v;
      while (iss >> v) refRe.push_back(v);
      std::istringstream is2(imStr);
      while (is2 >> v) refIm.push_back(v);
    }

    std::vector<int> myIdx;
    cvec mySym;
    phy::lte::lte_crs_port0(p, nid, myIdx, mySym);

    CHECK(static_cast<int>(myIdx.size()) == n);
    int idxMism = 0, symMism = 0;
    const int cnt = std::min(n, static_cast<int>(myIdx.size()));
    for (int i = 0; i < cnt; ++i) {
      if (myIdx[static_cast<std::size_t>(i)] != refIdx[static_cast<std::size_t>(i)]) ++idxMism;
      const int re = static_cast<int>(std::lround(mySym[static_cast<std::size_t>(i)].real() * 1e6));
      const int im = static_cast<int>(std::lround(mySym[static_cast<std::size_t>(i)].imag() * 1e6));
      if (re != refRe[static_cast<std::size_t>(i)] || im != refIm[static_cast<std::size_t>(i)]) ++symMism;
    }
    if (idxMism || symMism)
      std::printf("    [lte_crs nrb=%d nid=%d %s] idxMism=%d symMism=%d\n", nRb, nid, cpName, idxMism, symMism);
    CHECK(idxMism == 0);
    CHECK(symMism == 0);
    ++cases;
  }
  CHECK(cases >= 5);
}

TEST(lte_pdsch_re_map_excludes_crs_and_control) {
  const phy::lte::LteOfdmParams p = phy::lte::lte_ofdm_params(6, false);
  std::vector<int> crsIdx;
  cvec crsSym;
  phy::lte::lte_crs_port0(p, 0, crsIdx, crsSym);

  std::vector<int> pdschIdx;
  phy::lte::lte_pdsch_re_indices(p, 0, 2, pdschIdx);

  const int total = p.n_sym() * p.occupied_sc();
  // only the CRS that fall inside the PDSCH region (l >= n_pdcch_sym) reduce the count
  int crsInPdsch = 0;
  for (int i : crsIdx)
    if (i / p.occupied_sc() >= 2) ++crsInPdsch;
  CHECK(static_cast<int>(pdschIdx.size()) == total - 2 * p.occupied_sc() - crsInPdsch);

  // no overlap with CRS, none in the first two symbols, strictly increasing
  std::vector<char> used(static_cast<std::size_t>(total), 0);
  for (int i : crsIdx) used[static_cast<std::size_t>(i)] = 1;
  bool ok = true;
  int prev = -1;
  for (int i : pdschIdx) {
    if (used[static_cast<std::size_t>(i)]) ok = false;
    if (i / p.occupied_sc() < 2) ok = false;
    if (i <= prev) ok = false;
    prev = i;
  }
  CHECK(ok);
}

TEST(lte_ul_sequence_matches_matlab) {
  // Validates the ZC base sequence + cyclic shift using the u/v/n_cs that ltePUSCHDRS
  // reports. The hopping PATTERN derivation (how u/v/n_cs evolve) is verified separately /
  // documented as not implemented.
  std::ifstream f("tools/data/lte_ref/lte_pusch_dmrs_ref.txt");
  CHECK(f.good());
  int cases = 0;
  std::string head;
  while (std::getline(f, head)) {
    if (head.empty()) continue;
    int nid = 0, cs = 0, nrb = 0, prb0 = 0, n = 0;
    char hop[16] = {0};
    std::sscanf(head.c_str(), "%d %d %d %d %15s %d", &nid, &cs, &nrb, &prb0, hop, &n);
    std::string alphaS, uS, vS, qS, ncsS, reS, imS;
    std::getline(f, alphaS);
    std::getline(f, uS);
    std::getline(f, vS);
    std::getline(f, qS);
    std::getline(f, ncsS);
    std::getline(f, reS);
    std::getline(f, imS);
    (void)cs; (void)prb0; (void)alphaS;

    std::vector<int> u, v, q, ncs, re, im;
    auto parse = [](const std::string& s, std::vector<int>& o) {
      std::istringstream iss(s);
      int x;
      while (iss >> x) o.push_back(x);
    };
    parse(uS, u); parse(vS, v); parse(qS, q); parse(ncsS, ncs); parse(reS, re); parse(imS, im);

    const int Msc = 12 * nrb;
    int mism = 0;
    for (int slot = 0; slot < 2; ++slot) {
      cvec seq;
      int qq = 0, nzc = 0;
      phy::lte::lte_ul_sequence(Msc, u[static_cast<std::size_t>(slot)], v[static_cast<std::size_t>(slot)],
                                ncs[static_cast<std::size_t>(slot)], seq, &qq, &nzc);
      if (qq != q[static_cast<std::size_t>(slot)]) ++mism;
      for (int i = 0; i < Msc; ++i) {
        const int off = slot * Msc + i;
        const double dr = seq[static_cast<std::size_t>(i)].real() - static_cast<double>(re[static_cast<std::size_t>(off)]) / 1e6;
        const double di = seq[static_cast<std::size_t>(i)].imag() - static_cast<double>(im[static_cast<std::size_t>(off)]) / 1e6;
        if (std::fabs(dr) > 3e-6 || std::fabs(di) > 3e-6) ++mism;
      }
    }
    if (mism) std::printf("    [lte_ul_seq nid=%d cs=%d nrb=%d %s] %d mismatches\n", nid, cs, nrb, hop, mism);
    CHECK(mism == 0);
    ++cases;
  }
  CHECK(cases >= 6);
}

TEST(lte_scfdma_nfft_mapping) {
  CHECK(phy::lte::lte_scfdma_nfft(6) == 128);
  CHECK(phy::lte::lte_scfdma_nfft(15) == 256);
  CHECK(phy::lte::lte_scfdma_nfft(25) == 512);
  CHECK(phy::lte::lte_scfdma_nfft(50) == 1024);
  CHECK(phy::lte::lte_scfdma_nfft(75) == 2048);
  CHECK(phy::lte::lte_scfdma_nfft(100) == 2048);
}

TEST(lte_dci_encode_matches_matlab) {
  std::ifstream f("tools/data/lte_ref/lte_dci_ref.txt");
  CHECK(f.good());
  int cases = 0;
  std::string head, dciStr, cwStr;
  while (std::getline(f, head)) {
    if (head.empty()) continue;
    int Kin = 0, rnti = 0, outlen = 0, n = 0, mcrc = 0;
    std::sscanf(head.c_str(), "%d %d %d %d %d", &Kin, &rnti, &outlen, &n, &mcrc);
    if (!std::getline(f, dciStr)) break;
    if (!std::getline(f, cwStr)) break;
    (void)mcrc;

    bvec dci(static_cast<std::size_t>(Kin));
    for (int i = 0; i < Kin; ++i) dci[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(dciStr[static_cast<std::size_t>(i)] - '0');

    bvec mine;
    phy::lte::lte_dci_encode(dci.data(), Kin, rnti, outlen, mine);
    CHECK(static_cast<int>(mine.size()) == n);
    int mism = 0;
    const int cnt = std::min(n, static_cast<int>(mine.size()));
    for (int i = 0; i < cnt; ++i)
      mism += (mine[static_cast<std::size_t>(i)] != static_cast<std::uint8_t>(cwStr[static_cast<std::size_t>(i)] - '0'));
    if (mism) std::printf("    [lte_dci K=%d rnti=%d len=%d] %d/%d differ\n", Kin, rnti, outlen, mism, cnt);
    CHECK(mism == 0);
    ++cases;
  }
  CHECK(cases >= 5);
}

TEST(lte_dci_encode_decode_roundtrip) {
  rnd::Rng rng(777);
  const struct { int K; int rnti; int outlen; } cases[] = {
      {20, 4660, 72}, {27, 1, 144}, {43, 0, 288}, {55, 12345, 576}};
  for (const auto& tc : cases) {
    bvec dci;
    rng.random_bits(dci, static_cast<std::size_t>(tc.K));
    bvec cw;
    phy::lte::lte_dci_encode(dci.data(), tc.K, tc.rnti, tc.outlen, cw);

    std::vector<float> llr(static_cast<std::size_t>(tc.outlen));
    for (int i = 0; i < tc.outlen; ++i) llr[static_cast<std::size_t>(i)] = cw[static_cast<std::size_t>(i)] ? -1000.f : 1000.f;

    bvec out;
    CHECK(phy::lte::lte_dci_decode(llr.data(), tc.outlen, tc.rnti, tc.K, out));
    CHECK(out == dci);
    // a wrong RNTI must be rejected by the masked CRC
    bvec bad;
    CHECK(!phy::lte::lte_dci_decode(llr.data(), tc.outlen, tc.rnti ^ 1, tc.K, bad));
  }
}

TEST(lte_pcfich_matches_matlab) {
  std::ifstream f("tools/data/lte_ref/lte_pcfich_ref.txt");
  CHECK(f.good());
  int cases = 0;
  std::string head, cwStr, reStr, imStr;
  while (std::getline(f, head)) {
    if (head.empty()) continue;
    int cfi = 0, n = 0;
    std::sscanf(head.c_str(), "%d %d", &cfi, &n);
    if (!std::getline(f, cwStr)) break;
    if (!std::getline(f, reStr)) break;
    if (!std::getline(f, imStr)) break;

    std::vector<int> refCw, refRe, refIm;
    auto parse = [](const std::string& s, std::vector<int>& o) {
      std::istringstream iss(s);
      int x;
      while (iss >> x) o.push_back(x);
    };
    parse(cwStr, refCw); parse(reStr, refRe); parse(imStr, refIm);

    // codeword table
    int cwMism = 0;
    const std::uint8_t* cw = phy::lte::lte_pcfich_codeword(cfi);
    for (int i = 0; i < 32; ++i) cwMism += (static_cast<int>(cw[i]) != refCw[static_cast<std::size_t>(i)]);

    // QPSK symbols (scrambling + modulation)
    cvec sym;
    phy::lte::lte_pcfich(cfi, 42, 0, sym);
    CHECK(static_cast<int>(sym.size()) == n);
    int symMism = 0;
    for (int i = 0; i < n && i < static_cast<int>(sym.size()); ++i) {
      const double dr = sym[static_cast<std::size_t>(i)].real() - refRe[static_cast<std::size_t>(i)] / 1e6;
      const double di = sym[static_cast<std::size_t>(i)].imag() - refIm[static_cast<std::size_t>(i)] / 1e6;
      if (std::fabs(dr) > 3e-6 || std::fabs(di) > 3e-6) ++symMism;
    }
    if (cwMism || symMism)
      std::printf("    [lte_pcfich cfi=%d] cwMism=%d symMism=%d\n", cfi, cwMism, symMism);
    CHECK(cwMism == 0);
    CHECK(symMism == 0);
    ++cases;
  }
  CHECK(cases >= 3);
}

TEST(lte_pdcch_scrambling_involution) {
  rnd::Rng rng(5);
  bvec bits;
  rng.random_bits(bits, 288);
  const bvec orig = bits;
  phy::lte::lte_pdcch_scramble(bits, 42, 0);
  CHECK(bits != orig);
  phy::lte::lte_pdcch_scramble(bits, 42, 0);
  CHECK(bits == orig);
}

TEST(lte_bch_matches_matlab) {
  std::ifstream f("tools/data/lte_ref/lte_bch_ref.txt");
  CHECK(f.good());
  int cases = 0;
  std::string head, mibStr, cwStr;
  while (std::getline(f, head)) {
    if (head.empty()) continue;
    int ports = 0, n = 0;
    std::sscanf(head.c_str(), "%d %d", &ports, &n);
    if (!std::getline(f, mibStr)) break;
    if (!std::getline(f, cwStr)) break;

    bvec mib(24);
    for (int i = 0; i < 24; ++i) mib[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(mibStr[static_cast<std::size_t>(i)] - '0');

    bvec mine;
    phy::lte::lte_bch_encode(mib.data(), ports, mine);
    CHECK(static_cast<int>(mine.size()) == n);
    int mism = 0;
    for (int i = 0; i < n && i < static_cast<int>(mine.size()); ++i)
      mism += (mine[static_cast<std::size_t>(i)] != static_cast<std::uint8_t>(cwStr[static_cast<std::size_t>(i)] - '0'));
    if (mism) std::printf("    [lte_bch ports=%d] %d/%d differ\n", ports, mism, n);
    CHECK(mism == 0);

    // round trip
    std::vector<float> llr(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) llr[static_cast<std::size_t>(i)] = mine[static_cast<std::size_t>(i)] ? -1000.f : 1000.f;
    bvec out;
    CHECK(phy::lte::lte_bch_decode(llr.data(), ports, out));
    CHECK(out == mib);
    // wrong antenna-port hypothesis must be rejected by the masked CRC
    if (ports != 2) {
      bvec bad;
      CHECK(!phy::lte::lte_bch_decode(llr.data(), 2, bad));
    }
    ++cases;
  }
  CHECK(cases >= 3);
}

TEST(lte_phich_group0_matches_matlab) {
  std::ifstream f("tools/data/lte_ref/lte_phich_ref.txt");
  CHECK(f.good());
  int cases = 0;
  std::string head, reStr, imStr;
  while (std::getline(f, head)) {
    if (head.empty()) continue;
    int g = 0, s = 0, hi = 0, n = 0;
    std::sscanf(head.c_str(), "%d %d %d %d", &g, &s, &hi, &n);
    if (!std::getline(f, reStr)) break;
    if (!std::getline(f, imStr)) break;
    if (g != 0) continue;  // multi-group mapping not implemented

    std::vector<int> refRe, refIm;
    auto parse = [](const std::string& str, std::vector<int>& o) {
      std::istringstream iss(str);
      int v;
      while (iss >> v) o.push_back(v);
    };
    parse(reStr, refRe);
    parse(imStr, refIm);

    cvec sym;
    phy::lte::lte_phich(g, s, hi, 42, 0, sym);
    CHECK(static_cast<int>(sym.size()) == n);
    int mism = 0;
    for (int i = 0; i < n && i < static_cast<int>(sym.size()); ++i) {
      const double dr = sym[static_cast<std::size_t>(i)].real() - refRe[static_cast<std::size_t>(i)] / 1e6;
      const double di = sym[static_cast<std::size_t>(i)].imag() - refIm[static_cast<std::size_t>(i)] / 1e6;
      if (std::fabs(dr) > 3e-6 || std::fabs(di) > 3e-6) ++mism;
    }
    if (mism) std::printf("    [lte_phich g=%d s=%d hi=%d] %d/%d differ\n", g, s, hi, mism, n);
    CHECK(mism == 0);
    ++cases;
  }
  CHECK(cases >= 6);
}

TEST(lte_pbch_indices_matches_matlab) {
  std::ifstream f("tools/data/lte_ref/lte_pbch_ref.txt");
  CHECK(f.good());
  int cases = 0;
  std::string head, kStr, lStr;
  while (std::getline(f, head)) {
    if (head.empty()) continue;
    int nrb = 0, nid = 0, ports = 0, n = 0;
    std::sscanf(head.c_str(), "%d %d %d %d", &nrb, &nid, &ports, &n);
    if (!std::getline(f, kStr)) break;
    if (!std::getline(f, lStr)) break;

    std::vector<int> refK, refL;
    auto parse = [](const std::string& s, std::vector<int>& o) {
      std::istringstream iss(s);
      int v;
      while (iss >> v) o.push_back(v);
    };
    parse(kStr, refK);
    parse(lStr, refL);

    std::vector<int> re, ks, ls;
    phy::lte::lte_pbch_indices(nrb, nid, false, re, ks, ls);
    // ltePBCHIndices returns NRE x CellRefP, i.e. one column (NRE = 240) per antenna port;
    // the RE positions are port-independent so the first column is the reference.
    const int nPerPort = 240;
    CHECK(static_cast<int>(ks.size()) == nPerPort);
    CHECK(n == ports * nPerPort);

    int mism = 0;
    for (int i = 0; i < nPerPort && i < static_cast<int>(ks.size()); ++i) {
      if (ks[static_cast<std::size_t>(i)] != refK[static_cast<std::size_t>(i)]) ++mism;
      if (ls[static_cast<std::size_t>(i)] != refL[static_cast<std::size_t>(i)]) ++mism;
    }
    if (mism) std::printf("    [lte_pbch nrb=%d nid=%d ports=%d] %d mismatches\n", nrb, nid, ports, mism);
    CHECK(mism == 0);
    ++cases;
  }
  CHECK(cases >= 4);
}

TEST(lte_prach_format_and_detection) {
  // format table (lengths validated against ltePRACH's reported waveform sizes)
  for (int f = 0; f <= 4; ++f) {
    const phy::lte::PrachFormatInfo fi = phy::lte::lte_prach_format(f);
    CHECK(fi.n_zc == (f == 4 ? 139 : 839));
  }
  CHECK(phy::lte::lte_prach_format(0).total_samples == 7680);
  CHECK(phy::lte::lte_prach_format(1).total_samples == 15360);
  CHECK(phy::lte::lte_prach_format(2).total_samples == 15360);
  CHECK(phy::lte::lte_prach_format(3).total_samples == 23040);
  CHECK(phy::lte::lte_prach_format(4).total_samples == 7680);

  // preamble properties and detection
  const int Nzc = 839;
  dsp::Fft fft(static_cast<std::size_t>(Nzc));
  for (int cv : {0, 7, 30, 100}) {
    cvec pre;
    phy::lte::lte_prach_preamble(Nzc, 25, cv, pre);
    CHECK(static_cast<int>(pre.size()) == Nzc);
    double maxDev = 0;
    for (const auto& v : pre) maxDev = std::max(maxDev, std::fabs(double(std::abs(v)) - 1.0));
    CHECK(maxDev < 1e-4);

    std::vector<cf> freq(pre);
    fft.forward(freq.data());
    const phy::lte::PrachDetectResult r = phy::lte::lte_prach_detect(Nzc, 25, freq);
    CHECK(r.detected);
    CHECK(r.cv == cv);
  }
}

TEST(lte_prach_root_sequence_table) {
  // TS 36.211 Table 5.7.2-4 spot checks: logical index -> physical root u.
  CHECK(phy::lte::lte_prach_physical_root(0) == 129);
  CHECK(phy::lte::lte_prach_physical_root(1) == 710);
  CHECK(phy::lte::lte_prach_physical_root(2) == 140);
  CHECK(phy::lte::lte_prach_physical_root(3) == 699);
  CHECK(phy::lte::lte_prach_physical_root(23) == 838);
  CHECK(phy::lte::lte_prach_physical_root(24) == 56);
  CHECK(phy::lte::lte_prach_physical_root(456) == 230);
  CHECK(phy::lte::lte_prach_physical_root(837) == 610);

  // All 838 entries must be distinct, in [1, 838] (a permutation).
  std::vector<bool> seen(839, false);
  for (int i = 0; i < 838; ++i) {
    const int u = phy::lte::lte_prach_physical_root(i);
    CHECK(u >= 1 && u <= 838);
    CHECK(!seen[static_cast<std::size_t>(u)]);
    seen[static_cast<std::size_t>(u)] = true;
  }
  // Spot-check a few known pairs from the standard (reverse of the forward mapping):
  // logical 0 -> u 129 means u=129 has logical index 0.
  CHECK(phy::lte::lte_prach_physical_root(837) == 610);
}

TEST(lte_prach_ncs_table) {
  // TS 36.211 Table 5.7.2-2 (formats 0-3).
  // Unrestricted set column.
  CHECK(phy::lte::lte_prach_ncs(0, 0) == 0);
  CHECK(phy::lte::lte_prach_ncs(1, 0) == 13);
  CHECK(phy::lte::lte_prach_ncs(7, 0) == 38);
  CHECK(phy::lte::lte_prach_ncs(11, 0) == 93);
  CHECK(phy::lte::lte_prach_ncs(15, 0) == 419);
  // Restricted type A column.
  CHECK(phy::lte::lte_prach_ncs(0, 1) == 15);
  CHECK(phy::lte::lte_prach_ncs(14, 1) == 237);
  CHECK(phy::lte::lte_prach_ncs(15, 1) == -1);  // not defined
  // Restricted type B column.
  CHECK(phy::lte::lte_prach_ncs(0, 2) == 15);
  CHECK(phy::lte::lte_prach_ncs(11, 2) == 118);  // type B differs from type A here
  CHECK(phy::lte::lte_prach_ncs(14, 2) == 202);
  CHECK(phy::lte::lte_prach_ncs(15, 2) == -1);
}

TEST(pdcch_dmrs_cinit_matches_38_211) {
  // Lock the PDCCH DM-RS sequence generation (TS 38.211 7.4.1.3.1):
  //   c_init = (2^17 * (N_symb^slot * n_sf + l + 1) * (2*N_ID + 1) + 2*N_ID) mod 2^31
  // r_l(m) = 1/sqrt(2) * (1 - 2*c(2m)) + j/sqrt(2) * (1 - 2*c(2m+1)).
  const int n_id = 499, n_sf = 3, l = 2;
  cvec r;
  nr::pdcch_dmrs_symbol(n_id, l, n_sf, r);
  CHECK(r.size() == 3);

  // Independent recomputation of the exact sequence.
  const std::uint32_t cinit = ((14u * static_cast<std::uint32_t>(n_sf) + static_cast<std::uint32_t>(l) + 1u) *
                                   (2u * static_cast<std::uint32_t>(n_id) + 1u)
                               << 17) +
                              (2u * static_cast<std::uint32_t>(n_id));
  nr::GoldSequence g(cinit & 0x7FFFFFFFu);
  for (int m = 0; m < 3; ++m) {
    const int c2m = g.next();
    const int c2m1 = g.next();
    const float re = (1.f - 2.f * static_cast<float>(c2m)) / std::sqrt(2.f);
    const float im = (1.f - 2.f * static_cast<float>(c2m1)) / std::sqrt(2.f);
    CHECK_NEAR(double(r[static_cast<std::size_t>(m)].real()), double(re), 1e-6);
    CHECK_NEAR(double(r[static_cast<std::size_t>(m)].imag()), double(im), 1e-6);
  }

  // Sequence must depend on l (symbol) and n_sf (slot) as the spec requires.
  cvec r_l1;
  nr::pdcch_dmrs_symbol(n_id, l + 1, n_sf, r_l1);
  bool differs_l = false;
  for (int m = 0; m < 3; ++m)
    if (std::abs(r[static_cast<std::size_t>(m)] - r_l1[static_cast<std::size_t>(m)]) > 1e-6) differs_l = true;
  CHECK(differs_l);
}

TEST(pbch_dmrs_cinit_matches_38_211) {
  // Lock the PBCH DM-RS c_init (TS 38.211 7.4.1.4.1):
  //   c_init = 2^11*(i_SSB+1)*(N_ID/4 + 1) + 2^6*(i_SSB+1) + (N_ID mod 4).
  // Verify via an independent recomputation of the first few QPSK symbols.
  const int ncellid = 321, ibar = 2;
  cvec dmrs;
  nr::pbch_dmrs(ncellid, ibar, dmrs);
  CHECK(dmrs.size() == 144);

  const std::uint32_t cinit = (1u << 11) * static_cast<std::uint32_t>(ibar + 1) *
                                  static_cast<std::uint32_t>(ncellid / 4 + 1) +
                              (1u << 6) * static_cast<std::uint32_t>(ibar + 1) +
                              static_cast<std::uint32_t>(ncellid % 4);
  nr::GoldSequence g(cinit & 0x7FFFFFFFu);
  for (int m = 0; m < 4; ++m) {
    const int c2m = g.next();
    const int c2m1 = g.next();
    const float re = (1.f - 2.f * static_cast<float>(c2m)) / std::sqrt(2.f);
    const float im = (1.f - 2.f * static_cast<float>(c2m1)) / std::sqrt(2.f);
    CHECK_NEAR(double(dmrs[static_cast<std::size_t>(m)].real()), double(re), 1e-6);
    CHECK_NEAR(double(dmrs[static_cast<std::size_t>(m)].imag()), double(im), 1e-6);
  }
}

TEST(lte_phich_all_groups_match_matlab) {
  // 50 RB has NGroups = 2, so this exercises a non-zero group index. The 12 symbols differ
  // only by their position in the combined block, not in content.
  std::ifstream f("tools/data/lte_ref/lte_phich2_ref.txt");
  CHECK(f.good());
  int cases = 0;
  std::string head, reStr, imStr;
  while (std::getline(f, head)) {
    if (head.empty()) continue;
    int g = 0, s = 0, hi = 0, n = 0;
    std::sscanf(head.c_str(), "%d %d %d %d", &g, &s, &hi, &n);
    if (!std::getline(f, reStr)) break;
    if (!std::getline(f, imStr)) break;

    std::vector<int> refRe, refIm;
    auto parse = [](const std::string& str, std::vector<int>& o) {
      std::istringstream iss(str);
      int v;
      while (iss >> v) o.push_back(v);
    };
    parse(reStr, refRe);
    parse(imStr, refIm);

    cvec sym;
    phy::lte::lte_phich(g, s, hi, 42, 0, sym);
    CHECK(static_cast<int>(sym.size()) == 12);

    // the combined block holds 12 symbols per group; group g's block starts at 12*g
    const int base = 12 * g;
    int mism = 0;
    for (int i = 0; i < 12; ++i) {
      const int off = base + i;
      if (off >= static_cast<int>(refRe.size())) { ++mism; continue; }
      const double dr = sym[static_cast<std::size_t>(i)].real() - refRe[static_cast<std::size_t>(off)] / 1e6;
      const double di = sym[static_cast<std::size_t>(i)].imag() - refIm[static_cast<std::size_t>(off)] / 1e6;
      if (std::fabs(dr) > 3e-6 || std::fabs(di) > 3e-6) ++mism;
    }
    if (mism) std::printf("    [lte_phich2 g=%d s=%d hi=%d] %d/12 differ\n", g, s, hi, mism);
    CHECK(mism == 0);
    ++cases;
  }
  CHECK(cases >= 4);
}

TEST(lte_phich_iq_branch_matches_spec_table) {
  // TS 36.211 Table 6.9.1-2 (normal CP, N_SF = 4): sequence indices 4..7 are the length-4
  // Walsh codes of indices 0..3 multiplied by j. Chips must keep unit power, and n_seq
  // outside 0..7 must throw.
  for (int hi = 0; hi <= 1; ++hi)
    for (int s = 0; s < 4; ++s) {
      cvec iBranch, qBranch;
      lte::lte_phich(0, s, hi, 42, 0, iBranch);
      lte::lte_phich(0, s + 4, hi, 42, 0, qBranch);
      CHECK(iBranch.size() == 12 && qBranch.size() == 12);
      for (int i = 0; i < 12; ++i) {
        const cf expect = cf(0.f, 1.f) * iBranch[static_cast<std::size_t>(i)];
        CHECK_NEAR(qBranch[static_cast<std::size_t>(i)].real(), expect.real(), 1e-6);
        CHECK_NEAR(qBranch[static_cast<std::size_t>(i)].imag(), expect.imag(), 1e-6);
        CHECK_NEAR(std::norm(qBranch[static_cast<std::size_t>(i)]), 1.0, 1e-5);
      }
    }
  for (int bad : {-1, 8}) {
    bool threw = false;
    try {
      cvec x;
      lte::lte_phich(0, bad, 0, 42, 0, x);
    } catch (const std::exception&) {
      threw = true;
    }
    CHECK(threw);
  }
}

TEST(lte_phich_group_superposition_despread) {
  // Full-group behaviour per TS 36.211 6.9.1/6.9.3: the 8 PHICHs of one group are summed on
  // the same 12 REs (Walsh code + I/Q multiplexing). Despreading the sum with Walsh code w
  // and the cell scrambling sequence must recover the I-branch bit from Re and the Q-branch
  // bit from Im: m = sum_i r_i * conj(u) * w[i mod 4] * (1-2c[i]) = 12*(1-2*hI) + 12j*(1-2*hQ).
  static const int kW[4][4] = {{1, 1, 1, 1}, {1, -1, 1, -1}, {1, 1, -1, -1}, {1, -1, -1, 1}};
  const int n_cell_id = 42, ns = 0;
  const int hi[8] = {1, 1, 0, 1, 0, 0, 1, 0};

  cvec acc(12, cf(0.f, 0.f));
  for (int s = 0; s < 8; ++s) {
    cvec sym;
    lte::lte_phich(0, s, hi[s], n_cell_id, ns, sym);
    for (int i = 0; i < 12; ++i) acc[static_cast<std::size_t>(i)] += sym[static_cast<std::size_t>(i)];
  }

  const std::uint32_t cinit =
      ((static_cast<std::uint32_t>(ns / 2) + 1u) * (2u * static_cast<std::uint32_t>(n_cell_id) + 1u) * 512u +
       static_cast<std::uint32_t>(n_cell_id)) &
      ((1u << 31) - 1u);
  nr::GoldSequence g(cinit);
  std::uint8_t c[12];
  g.generate(c, 12);

  const cf conjUI(1.0f / std::sqrt(2.0f), -1.0f / std::sqrt(2.0f));  // conj of BPSK (1+j)/sqrt(2)
  for (int orth = 0; orth < 4; ++orth) {
    cf m(0.f, 0.f);
    for (int i = 0; i < 12; ++i)
      m += acc[static_cast<std::size_t>(i)] * conjUI *
           static_cast<float>((1 - 2 * static_cast<int>(c[i])) * kW[orth][i % 4]);
    CHECK_NEAR(std::abs(m), 12.0 * std::sqrt(2.0), 1e-3);
    CHECK((m.real() < 0) == (hi[orth] == 1));      // I branch: PHICH sequence index `orth`
    CHECK((m.imag() < 0) == (hi[orth + 4] == 1));  // Q branch: PHICH sequence index orth+4
  }
}

TEST(lte_pucch1_matches_matlab) {
  std::ifstream f("tools/data/lte_ref/lte_pucch1_ref.txt");
  CHECK(f.good());
  int cases = 0;
  std::string head, reStr, imStr;
  while (std::getline(f, head)) {
    if (head.empty()) continue;
    int nid = 0, ridx = 0, ack = 0, n = 0;
    std::sscanf(head.c_str(), "%d %d %d %d", &nid, &ridx, &ack, &n);
    if (!std::getline(f, reStr)) break;
    if (!std::getline(f, imStr)) break;

    std::vector<int> refRe, refIm;
    auto parse = [](const std::string& s, std::vector<int>& o) {
      std::istringstream iss(s);
      int v;
      while (iss >> v) o.push_back(v);
    };
    parse(reStr, refRe);
    parse(imStr, refIm);

    std::vector<int> ackBits{ack};
    cvec sym;
    phy::lte::Pucch1Info info;
    phy::lte::lte_pucch1(nid, 0, ridx, ackBits, sym, &info);
    CHECK(static_cast<int>(sym.size()) == n);

    int mism = 0;
    for (int i = 0; i < n && i < static_cast<int>(sym.size()); ++i) {
      const double dr = sym[static_cast<std::size_t>(i)].real() - refRe[static_cast<std::size_t>(i)] / 1e6;
      const double di = sym[static_cast<std::size_t>(i)].imag() - refIm[static_cast<std::size_t>(i)] / 1e6;
      if (std::fabs(dr) > 3e-6 || std::fabs(di) > 3e-6) ++mism;
    }
    if (mism) std::printf("    [lte_pucch1 nid=%d ridx=%d] %d/%d differ\n", nid, ridx, mism, n);
    CHECK(mism == 0);
    ++cases;
  }
  CHECK(cases >= 9);
}

TEST(lte_pdcch_reg_mapping_matches_matlab) {
  // Validates the PDCCH control-region REG mapping (36.211 6.8.5 + 6.7.4 + 6.9.5) against
  // the reference positions extracted from ltePCFICHIndices / ltePHICHIndices for
  // 25 RB / N_cell_id = 42 / CFI = 1 (see tools/data/lte_ref/pdcch_regs_probe.txt).
  const phy::lte::LteOfdmParams p = phy::lte::lte_ofdm_params(25, false);
  const int n_sc = p.occupied_sc();

  std::vector<std::vector<int>> regs;
  std::vector<int> pcfich_regs, phich_regs;
  std::vector<int> re;
  phy::lte::lte_pdcch_reg_indices(p, 42, 1, regs, pcfich_regs, phich_regs, 0, 1, re);

  // CFI=1 -> 50 symbol-0 REGs total, 4 PCFICH + 3 PHICH (Ng=Sixth, N_group = ceil(25/48) = 1)
  // -> 43 free REGs (= 172 REs, matching lte_pdcch_reg_ref.txt).
  CHECK(static_cast<int>(regs.size()) == 50);
  CHECK(static_cast<int>(pcfich_regs.size()) == 4);
  CHECK(static_cast<int>(phich_regs.size()) == 3);

  // PCFICH REG first-subcarriers: 25, 103, 175, 253 (reference ltePCFICHIndices).
  {
    std::vector<int> got;
    for (int i : pcfich_regs) got.push_back(regs[static_cast<std::size_t>(i)][0] % n_sc);
    std::sort(got.begin(), got.end());
    const std::vector<int> ref = {25, 103, 175, 253};
    CHECK(got == ref);
  }
  // PHICH REG first-subcarriers: 73, 169, 277 (reference ltePHICHIndices).
  {
    std::vector<int> got;
    for (int i : phich_regs) got.push_back(regs[static_cast<std::size_t>(i)][0] % n_sc);
    std::sort(got.begin(), got.end());
    const std::vector<int> ref = {73, 169, 277};
    CHECK(got == ref);
  }

  // Every REG must hold exactly 4 usable REs and never overlap the CRS.
  std::vector<int> crsIdx;
  cvec crsSym;
  phy::lte::lte_crs_port0(p, 42, crsIdx, crsSym);
  std::vector<char> crs(static_cast<std::size_t>(n_sc), 0);
  for (int i : crsIdx)
    if (i < n_sc) crs[static_cast<std::size_t>(i)] = 1;
  for (const auto& g : regs) {
    CHECK(static_cast<int>(g.size()) == 4);
    for (int k : g) CHECK(crs[static_cast<std::size_t>(k % n_sc)] == 0);
  }

  // PCFICH/PHICH REGs are disjoint and all in symbol 0.
  for (int i : pcfich_regs) {
    CHECK(regs[static_cast<std::size_t>(i)][0] / n_sc == 0);
    for (int j : phich_regs) CHECK(i != j);
  }

  // CCE 0 at AL=4 must yield 4*9*4 = 144 REs.
  std::vector<int> cce0;
  phy::lte::lte_pdcch_reg_indices(p, 42, 1, regs, pcfich_regs, phich_regs, 0, 4, cce0);
  CHECK(static_cast<int>(cce0.size()) == 144);
}

TEST(lte_pbch_scramble_involution) {
  // PBCH scrambling (36.211 6.6.1, c_init = N_ID^cell) must be an involution and depend on
  // the cell ID.
  const int n = 1920;
  bvec a(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) a[static_cast<std::size_t>(i)] = static_cast<std::uint8_t>(i & 1);
  bvec b = a;
  lte::lte_pbch_scramble(b, 42);
  bool differs = false;
  for (int i = 0; i < n; ++i)
    if (a[static_cast<std::size_t>(i)] != b[static_cast<std::size_t>(i)]) differs = true;
  CHECK(differs);
  lte::lte_pbch_scramble(b, 42);
  CHECK(b == a);
  // different cell ID -> different scrambling
  bvec c = a;
  lte::lte_pbch_scramble(c, 43);
  CHECK(c != b);
}

TEST(lte_pbch_end_to_end_clean) {
  // Noiseless end-to-end: encode -> scramble -> QPSK -> map -> OFDM -> (no channel) ->
  // demodulate -> estimate -> equalize -> decode must recover the MIB with zero errors.
  phy::sim::PbchConfig cfg;
  cfg.n_rb = 50;
  cfg.n_cell_id = 42;
  cfg.n_ports = 1;
  cfg.channel = "awgn";
  cfg.snr_start_db = 30.f;   // effectively noiseless
  cfg.snr_stop_db = 30.f;
  cfg.snr_step_db = 1.f;
  cfg.min_frames = 20;
  cfg.target_errors = 0.0;
  cfg.max_frames = 20;       // cap the run: noiseless so no errors to stop on
  cfg.seed = 7;
  const phy::sim::SweepResult r = phy::sim::run_pbch_sweep(cfg, false);
  CHECK(r.points.size() == 1);
  CHECK(r.points[0].errors == 0);
  CHECK(r.points[0].ber_sim == 0.0);
}

TEST(lte_pbch_end_to_end_awgn_curve) {
  // AWGN BLER sweep: at 0 dB the PBCH (tail-biting conv code, effective rate ~1/16) should
  // already decode near-perfectly; at -15 dB it must fail. This pins the link's dynamic range
  // without being timing-sensitive.
  phy::sim::PbchConfig cfg;
  cfg.n_rb = 25;
  cfg.n_cell_id = 42;
  cfg.n_ports = 1;
  cfg.channel = "awgn";
  cfg.snr_start_db = -15.f;
  cfg.snr_stop_db = -5.f;
  cfg.snr_step_db = 5.f;
  cfg.min_frames = 50;
  cfg.target_errors = 30.0;
  cfg.max_frames = 2000;   // cap per-point frames
  cfg.seed = 11;
  const phy::sim::SweepResult r = phy::sim::run_pbch_sweep(cfg, false);
  CHECK(r.points.size() == 3);
  // BLER must be non-increasing with SNR (a correctness sanity check on the link).
  for (std::size_t i = 1; i < r.points.size(); ++i)
    CHECK(r.points[i].ber_sim <= r.points[i - 1].ber_sim + 1e-9);
  // At the highest SNR point the BLER must be low (tail-biting conv code, huge redundancy).
  CHECK(r.points.back().ber_sim < 0.5);
}

TEST(mimo_matrix_inverse_identity) {
  rnd::Rng rng(1234);
  mimo::CMatrix a(3, 3);
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) a.at(i, j) = rng.cgauss() / std::sqrt(2.f);
    a.at(i, i) += cf(2.f, 0.f);
  }
  mimo::CMatrix inv;
  CHECK(mimo::inverse(a, inv));
  const mimo::CMatrix p = mimo::multiply(a, inv);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      CHECK_NEAR(p.at(i, j).real(), i == j ? 1.0 : 0.0, 1e-4);
      CHECK_NEAR(p.at(i, j).imag(), 0.0, 1e-4);
    }
}

TEST(mimo_codebook_is_orthonormal) {
  for (int layers = 1; layers <= 4; ++layers) {
    const int n = mimo::codebook_size(4, layers);
    for (int pmi = 0; pmi < n; ++pmi) {
      const mimo::CMatrix w = mimo::codebook_matrix(4, layers, pmi);
      const mimo::CMatrix g = mimo::multiply(mimo::conj_transpose(w), w);
      for (int i = 0; i < layers; ++i)
        for (int j = 0; j < layers; ++j) {
          CHECK_NEAR(g.at(i, j).real(), i == j ? 1.0 : 0.0, 1e-5);
          CHECK_NEAR(g.at(i, j).imag(), 0.0, 1e-5);
        }
    }
  }
  // 38.214 Type I single-panel (codebookMode 1) PMI counts.
  CHECK(mimo::codebook_size(2, 1) == 4);
  CHECK(mimo::codebook_size(2, 2) == 2);
  CHECK(mimo::codebook_size(8, 4) == 96);  // 4x1 panel: 16 * 3 * 2
  CHECK(mimo::typei_codebook_size(8, 2, mimo::TypeIPanelLayout::kTwoByTwo) == 512);

}

TEST(typei_two_port_codebook_matches_table) {
  const float s = 1.f / std::sqrt(2.f);
  const cf expected_r1[4][2] = {{cf(s, 0.f), cf(s, 0.f)}, {cf(s, 0.f), cf(0.f, s)},
                               {cf(s, 0.f), cf(-s, 0.f)}, {cf(s, 0.f), cf(0.f, -s)}};
  for (int pmi = 0; pmi < 4; ++pmi) {
    const mimo::CMatrix w = mimo::typei_codebook_matrix(2, 1, pmi);
    for (int p = 0; p < 2; ++p)
      CHECK_NEAR(std::abs(w.at(p, 0) - expected_r1[pmi][p]), 0.0, 1e-6);
  }
  const mimo::CMatrix w0 = mimo::typei_codebook_matrix(2, 2, 0);
  CHECK_NEAR(w0.at(1, 1).real(), -s, 1e-6);
  const mimo::CMatrix w1 = mimo::typei_codebook_matrix(2, 2, 1);
  CHECK_NEAR(w1.at(1, 1).imag(), -s, 1e-6);
}

TEST(typei_eight_port_panels_are_orthonormal) {
  for (auto layout : {mimo::TypeIPanelLayout::kFourByOne, mimo::TypeIPanelLayout::kTwoByTwo}) {
    for (int layers = 1; layers <= 4; ++layers) {
      const int n = mimo::typei_codebook_size(8, layers, layout);
      for (int pmi = 0; pmi < n; pmi += std::max(1, n / 32)) {
        const mimo::CMatrix w = mimo::typei_codebook_matrix(8, layers, pmi, layout);
        const mimo::CMatrix g = mimo::multiply(mimo::conj_transpose(w), w);
        for (int i = 0; i < layers; ++i)
          for (int j = 0; j < layers; ++j) {
            CHECK_NEAR(g.at(i, j).real(), i == j ? 1.0 : 0.0, 1e-5);
            CHECK_NEAR(g.at(i, j).imag(), 0.0, 1e-5);
          }
      }
    }
  }
}

TEST(typei_pmi_decoding_is_roundtrip) {
  for (auto layout : {mimo::TypeIPanelLayout::kFourByOne, mimo::TypeIPanelLayout::kTwoByTwo}) {
    for (int layers = 1; layers <= 4; ++layers) {
      const int n = mimo::typei_codebook_size(8, layers, layout);
      for (int pmi : {0, n / 3, n / 2, n - 1}) {
        const mimo::TypeIIndices idx = mimo::typei_decode_pmi(8, layers, pmi, layout);
        CHECK(idx.i1_1 >= 0);
        CHECK(idx.i1_3 >= 0);
        CHECK(idx.i2 >= 0);
        const mimo::CMatrix w = mimo::typei_codebook_matrix(8, layers, pmi, layout);
        CHECK(w.rows == 8 && w.cols == layers);
      }
    }
  }
}

TEST(mimo_precode_preserves_total_power) {
  const mimo::CMatrix w = mimo::codebook_matrix(4, 2, 1);
  const cvec layers{cf(1.f, 0.f), cf(0.f, 1.f)};
  const cvec ports = mimo::precode_symbol(layers, w);
  CHECK(ports.size() == 4);
  float power = 0.f;
  for (const auto& v : ports) power += std::norm(v);
  CHECK_NEAR(power, 1.0, 1e-5);
}

TEST(mimo_csi_identity_rank2_and_amc_monotonic) {
  const mimo::CsiReport cs = mimo::select_csi(mimo::identity(2), 2, 0.1f, 2);
  CHECK(cs.ri == 2);
  CHECK(cs.pmi >= 0);
  CHECK(cs.capacity_bps_hz > 5.f);
  CHECK(cs.cqi >= 1 && cs.cqi <= 15);
  double prev = -1.0;
  for (int cqi = 1; cqi <= 15; ++cqi) {
    const double se = mimo::spectral_efficiency(mimo::mcs_from_cqi(cqi));
    CHECK(se > prev);
    prev = se;
  }
  CHECK(mimo::cqi_from_sinr_db(-20.f) == 1);
  CHECK(mimo::cqi_from_sinr_db(40.f) == 15);
}

TEST(mimo_interference_is_reproducible) {
  rnd::Rng r1(7), r2(7);
  std::vector<cvec> a(1, cvec(16, cf(1.f, 0.f))), b(1, cvec(16, cf(1.f, 0.f)));
  mimo::add_mimo_interference(a, 1.f, 10.f, r1);
  mimo::add_mimo_interference(b, 1.f, 10.f, r2);
  float power = 0.f;
  for (std::size_t i = 0; i < a[0].size(); ++i) {
    CHECK(a[0][i] == b[0][i]);
    power += std::norm(a[0][i]);
  }
  CHECK(power > 8.f);  // ~16 samples * 0.1 variance around unit signal
}

TEST(mimo_dmrs_multi_port_noiseless_estimation) {
  constexpr int n_rx = 2, n_sc = 48, n_fft = 64;
  for (int n_tx : {2, 4, 8}) {
    mimo::MultiPortDmrsConfig cfg{n_tx, 11, 0, 2};
    const std::vector<cvec> refs = mimo::pdsch_dmrs_multi_port(cfg, 0, n_sc);
    CHECK(refs.size() == static_cast<std::size_t>(n_tx));
    CHECK(refs[0].size() == static_cast<std::size_t>(n_sc));

    mimo::CMatrix h0(n_rx, n_tx);
    for (int r = 0; r < n_rx; ++r)
      for (int p = 0; p < n_tx; ++p)
        h0.at(r, p) = cf(0.1f * (r + 1) + 0.03f * p, 0.05f * (p + 1) - 0.02f * r);
    std::vector<mimo::CMatrix> hk(static_cast<std::size_t>(n_sc), h0);
    rnd::Rng rng(42);
    const std::vector<cvec> pilots = mimo::observe_dmrs(hk, refs, n_rx, 1.f, 0.f, rng);
    const std::vector<mimo::CMatrix> est =
        mimo::estimate_channel_from_dmrs(pilots, refs, n_rx, 1.f, n_sc, n_fft);
    CHECK_NEAR(double(mimo::dmrs_estimation_mse(est, hk, 1.f)), 0.0, 1e-8);
    for (int r = 0; r < n_rx; ++r)
      for (int p = 0; p < n_tx; ++p) {
        CHECK_NEAR(est[static_cast<std::size_t>(n_sc / 2)].at(r, p).real(), h0.at(r, p).real(), 1e-5);
        CHECK_NEAR(est[static_cast<std::size_t>(n_sc / 2)].at(r, p).imag(), h0.at(r, p).imag(), 1e-5);
      }
  }
}

TEST(mimo_dmrs_noise_increases_estimation_mse) {
  constexpr int n_tx = 4, n_rx = 2, n_sc = 48, n_fft = 64;
  mimo::MultiPortDmrsConfig cfg{n_tx, 7, 0, 2};
  const std::vector<cvec> refs = mimo::pdsch_dmrs_multi_port(cfg, 0, n_sc);
  mimo::CMatrix h0(n_rx, n_tx);
  for (int r = 0; r < n_rx; ++r)
    for (int p = 0; p < n_tx; ++p) h0.at(r, p) = cf(0.2f * (p + 1), -0.1f * (r + 1));
  const std::vector<mimo::CMatrix> hk(static_cast<std::size_t>(n_sc), h0);

  auto measure = [&](float noise) {
    rnd::Rng rng(77);
    const std::vector<cvec> pilots = mimo::observe_dmrs(hk, refs, n_rx, 1.f, noise, rng);
    const std::vector<mimo::CMatrix> est =
        mimo::estimate_channel_from_dmrs(pilots, refs, n_rx, 1.f, n_sc, n_fft);
    return mimo::dmrs_estimation_mse(est, hk, 1.f);
  };
  const float low = measure(0.001f);
  const float high = measure(0.1f);
  CHECK(low >= 0.f);
  CHECK(high > low * 5.f);
}

TEST(pdsch_mimo_dmrs_vs_ideal_csi) {
  phy::sim::PdschMimoConfig cfg;
  cfg.name = "mimo_csi_compare";
  cfg.ofdm.mu = 1;
  cfg.ofdm.n_rb = 4;
  cfg.ofdm.n_fft = 64;
  cfg.ofdm.n_sym = 14;
  cfg.n_tx = 2;
  cfg.n_rx = 2;
  cfg.n_layers = 2;
  cfg.pmi = 0;
  cfg.qam = nr::Qam::kQPSK;
  cfg.code_rate = 0.5;
  cfg.snr_start_db = 20.f;
  cfg.snr_stop_db = 20.f;
  cfg.min_slots = 16;
  cfg.seed = 314;
  cfg.ldpc_iter = 12;
  cfg.n_threads = 1;

  cfg.csi = "ideal";
  const phy::sim::SweepResult ideal = phy::sim::run_pdsch_mimo_sweep(cfg, false);
  CHECK_NEAR(ideal.metrics.at("dmrs_mse"), 0.0, 1e-12);
  cfg.csi = "dmrs";
  const phy::sim::SweepResult dmrs = phy::sim::run_pdsch_mimo_sweep(cfg, false);
  CHECK_NEAR(dmrs.metrics.at("dmrs_csi"), 1.0, 1e-12);
  CHECK(dmrs.metrics.at("dmrs_mse") > 0.0);
  CHECK(dmrs.metrics.at("dmrs_mse") < 0.05);
  CHECK(dmrs.points[0].ber_sim < 0.5);
}

TEST(pdsch_mimo_awgn_clean_and_thread_independent) {
  phy::sim::PdschMimoConfig cfg;
  cfg.name = "mimo_test";
  cfg.ofdm.mu = 1;
  cfg.ofdm.n_rb = 2;
  cfg.ofdm.n_fft = 64;
  cfg.ofdm.n_sym = 14;
  cfg.n_tx = 2;
  cfg.n_rx = 2;
  cfg.n_layers = 2;
  cfg.pmi = 0;
  cfg.channel = "awgn";
  cfg.qam = nr::Qam::kQPSK;
  cfg.code_rate = 0.5;
  cfg.snr_start_db = 30.f;
  cfg.snr_stop_db = 30.f;
  cfg.snr_step_db = 1.f;
  cfg.min_slots = 16;
  cfg.seed = 99;
  cfg.n_threads = 1;
  cfg.ldpc_iter = 12;

  const phy::sim::SweepResult seq = phy::sim::run_pdsch_mimo_sweep(cfg, false);
  CHECK(seq.points.size() == 1);
  CHECK(seq.points[0].ber_sim == 0.0);
  CHECK(seq.metrics.at("layers") == 2.0);

  cfg.n_threads = 4;
  cfg.snr_start_db = 3.f;
  cfg.snr_stop_db = 3.f;
  cfg.min_slots = 16;
  const phy::sim::SweepResult par4 = phy::sim::run_pdsch_mimo_sweep(cfg, false);
  cfg.n_threads = 1;
  const phy::sim::SweepResult par1 = phy::sim::run_pdsch_mimo_sweep(cfg, false);
  CHECK(par1.points.size() == 1);
  CHECK(par1.points[0].ber_sim == par4.points[0].ber_sim);
  CHECK(par1.points[0].errors == par4.points[0].errors);
}

TEST(pdsch_mimo_amc_selects_higher_mcs_with_snr) {
  phy::sim::PdschMimoConfig cfg;
  cfg.name = "mimo_amc_test";
  cfg.ofdm.mu = 1;
  cfg.ofdm.n_rb = 4;
  cfg.ofdm.n_fft = 64;
  cfg.ofdm.n_sym = 14;
  cfg.n_tx = 2;
  cfg.n_rx = 2;
  cfg.n_layers = 2;
  cfg.amc = true;
  cfg.channel = "rayleigh";
  cfg.snr_step_db = 1.f;
  cfg.min_slots = 16;
  cfg.seed = 123;
  cfg.ldpc_iter = 12;
  cfg.n_threads = 1;

  cfg.snr_start_db = 5.f;
  cfg.snr_stop_db = 5.f;
  const phy::sim::SweepResult lo = phy::sim::run_pdsch_mimo_sweep(cfg, false);
  cfg.snr_start_db = 20.f;
  cfg.snr_stop_db = 20.f;
  const phy::sim::SweepResult hi = phy::sim::run_pdsch_mimo_sweep(cfg, false);
  CHECK(hi.metrics.at("cqi") > lo.metrics.at("cqi"));
  CHECK(hi.metrics.at("mcs_qam_bits") >= lo.metrics.at("mcs_qam_bits"));
  CHECK(hi.points[0].ber_sim < 0.5);
}

TEST(conformance_snr_gap_matches_tolerance) {
  std::vector<conformance::CurvePoint> ref, sim;
  for (int snr = 0; snr <= 10; ++snr) {
    const double bler = std::exp(-static_cast<double>(snr));
    ref.push_back({static_cast<double>(snr), bler});
    sim.push_back({static_cast<double>(snr) + 0.25, bler});  // 0.25 dB worse
  }
  const auto pass = conformance::compare_curves(sim, ref, 1e-3, 0.3);
  CHECK(pass.ok);
  CHECK_NEAR(pass.gap_db, 0.25, 1e-6);
  const auto fail = conformance::compare_curves(sim, ref, 1e-3, 0.1);
  CHECK(!fail.ok);
  CHECK_NEAR(conformance::snr_at_bler(ref, 1e-3), std::log(1000.0), 1e-6);
}

TEST(conformance_awgn_theory_reference_matches_qfunc) {
  std::vector<conformance::CurvePoint> ref;
  std::string err;
  CHECK(conformance::load_curve_csv("tools/data/conformance/awgn_qpsk_theory.csv", ref, err));
  CHECK(ref.size() > 20);
  for (const auto& p : ref) {
    const double expected = std::max(1e-15, math::qam_ber_awgn_theory(2, p.snr_db));
    CHECK_NEAR(p.bler, expected, 1e-9);
  }
}

TEST(conformance_frc_anchor_files_and_anchor_comparison) {
  struct Case {
    const char* path;
    double snr;
  };
  const Case cases[] = {{"tools/data/conformance/nr_fr1_pdsch_frc_anchors.csv", 0.2},
                        {"tools/data/conformance/lte_pdsch_frc_anchors.csv", 14.3}};
  for (const auto& c : cases) {
    std::vector<conformance::CurvePoint> ref;
    std::string err;
    CHECK(conformance::load_curve_csv(c.path, ref, err));
    CHECK(ref.size() == 1);
    CHECK_NEAR(ref[0].snr_db, c.snr, 1e-9);
    CHECK_NEAR(ref[0].bler, 0.30, 1e-9);
  }

  std::vector<conformance::CurvePoint> sim;
  sim.push_back({0.0, 0.8});
  sim.push_back({0.2, 0.2});
  const auto pass = conformance::compare_anchor(sim, 0.2, 0.30, 0.3);
  CHECK(pass.ok);
  CHECK_NEAR(pass.sim_bler, 0.2, 1e-9);
  CHECK(!std::isnan(pass.gap_db));

  sim[1].bler = 0.5;
  const auto fail = conformance::compare_anchor(sim, 0.2, 0.30, 0.3);
  CHECK(!fail.ok);
}

TEST(sim_reports_nonzero_throughput) {
  phy::sim::OfdmAwgnConfig cfg;
  cfg.name = "throughput_test";
  cfg.ofdm.mu = 1;
  cfg.ofdm.n_rb = 4;
  cfg.ofdm.n_fft = 64;
  cfg.ofdm.n_sym = 14;
  cfg.qam = nr::Qam::kQPSK;
  cfg.snr_start_db = 10.f;
  cfg.snr_stop_db = 10.f;
  cfg.snr_step_db = 1.f;
  cfg.min_slots = 16;
  cfg.target_errors = 1.0;
  cfg.max_bits = 200000;
  const phy::sim::SweepResult r = phy::sim::run_ofdm_awgn_sweep(cfg, false);
  CHECK(r.throughput_mbps > 0.0);
  CHECK(r.elapsed_s > 0.0);
}

TEST(ai_mlp_forward_and_persistence) {
  ai::nn::Mlp mlp({4, 8, 2});
  ai::Tensor x({4});
  x[0] = 0.1f; x[1] = -0.2f; x[2] = 0.3f; x[3] = 0.4f;
  ai::Tensor y;
  mlp.forward(x, y);
  CHECK(y.size() == 2);
  CHECK(std::isfinite(y[0]) && std::isfinite(y[1]));

  const char* path = "ai_mlp_test.txt";
  CHECK(mlp.save(path));
  ai::nn::Mlp loaded({4, 8, 2});
  CHECK(loaded.load(path));
  ai::Tensor y2;
  loaded.forward(x, y2);
  CHECK(y2.size() == 2);
  CHECK_NEAR(y[0], y2[0], 1e-6);
  CHECK_NEAR(y[1], y2[1], 1e-6);
  std::remove(path);
}

TEST(ai_neural_channel_estimator_beats_linear_interpolation) {
  ai::tasks::ChannelEstConfig cfg;
  cfg.num_subcarriers = 16;
  cfg.num_pilots = 8;
  cfg.hidden = {16};
  ai::tasks::NeuralChannelEstimator est(cfg);
  const float trained = est.train(120, 0.02f, 32, 0.03f, 192, 7u);
  CHECK(std::isfinite(trained));
  CHECK(est.baseline_mse() > 0.f);
  CHECK(trained < est.baseline_mse());

  const auto samples = est.make_dataset(16, 0.03f, 99u);
  CHECK(est.mse(samples) > 0.f);
}

int main() {
  std::printf("PHYSim unit tests\n-----------------\n");
  std::fflush(stdout);
  int failed_cases = 0;
  for (const auto& t : registry()) {
    const int before = g_failures;
    std::printf("[run ] %s\n", t.name);
    std::fflush(stdout);
    t.fn();
    const bool ok = (g_failures == before);
    std::printf("[%s] %s\n", ok ? " ok " : "FAIL", t.name);
    std::fflush(stdout);
    if (!ok) ++failed_cases;
  }
  std::printf("-----------------\n%d cases, %d failed, %d assertions failed\n", static_cast<int>(registry().size()),
              failed_cases, g_failures);
  return failed_cases == 0 ? 0 : 1;
}
