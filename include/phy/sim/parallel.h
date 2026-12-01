// phy/sim/parallel.h
// Thread-parallel Monte Carlo infrastructure (header-only, zero external dependencies --
// std::thread only, no OpenMP runtime). Two invariants:
//
//   1. Reproducibility: every slot seeds its own RNG from slot_seed(seed, snr_idx, slot),
//      so the simulated samples -- and therefore the BER/BLER -- are identical for any
//      thread count. Parallelism only changes *when* a slot runs, never *what* it draws.
//   2. No shared mutable state: the slot body must write only to its own result slot
//      (indexed by the parallel index); reduction happens sequentially afterwards.
//
// Slots are executed in fixed-size chunks (kSlotChunk) so the early-stop criteria of the
// sweeps still apply; the chunk size is deliberately independent of the thread count.
#pragma once

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <thread>
#include <vector>

namespace phy::sim {

// Slots per parallel batch. Small enough that early-stop overshoot is negligible for the
// coded links (one slot is expensive), large enough that thread overhead stays trivial.
inline constexpr std::uint64_t kSlotChunk = 16;

// Resolve the requested worker count: 0 = auto (hardware concurrency), n > 0 = exactly n.
// The environment variable PHY_SIM_THREADS (>0) overrides the requested value, which lets
// scripts pin concurrency without touching configs.
inline int resolve_threads(int requested) {
  if (const char* env = std::getenv("PHY_SIM_THREADS")) {
    const int v = std::atoi(env);
    if (v > 0) requested = v;
  }
  if (requested <= 0) {
    const unsigned hc = std::thread::hardware_concurrency();
    return hc > 0 ? static_cast<int>(hc) : 1;
  }
  return requested;
}

// Execute body(i) for i in [0, count) over n_threads workers using static contiguous
// partitioning. With n_threads <= 1 (or empty range) runs inline on the calling thread.
template <typename F>
inline void parallel_for(int n_threads, std::uint64_t count, F&& body) {
  if (n_threads <= 1 || count <= 1) {
    for (std::uint64_t i = 0; i < count; ++i) body(i);
    return;
  }
  const std::uint64_t nt = std::min(static_cast<std::uint64_t>(n_threads), count);
  std::vector<std::thread> pool;
  pool.reserve(static_cast<std::size_t>(nt - 1));
  auto worker = [&](std::uint64_t t) {
    const std::uint64_t base = count / nt;
    const std::uint64_t rem = count % nt;
    const std::uint64_t lo = t * base + std::min(t, rem);
    const std::uint64_t hi = lo + base + (t < rem ? 1 : 0);
    for (std::uint64_t i = lo; i < hi; ++i) body(i);
  };
  for (std::uint64_t t = 1; t < nt; ++t) pool.emplace_back(worker, t);
  worker(0);
  for (auto& th : pool) th.join();
}

// Deterministic per-slot seed (splitmix64 finalizer over the (base, snr_idx, slot) tuple).
// Distinct slots get statistically independent streams; the mapping is thread-count
// independent, which is what makes parallel and sequential runs bit-identical.
inline std::uint64_t slot_seed(std::uint64_t base, std::uint64_t snr_idx, std::uint64_t slot) {
  std::uint64_t z = base + 0x9E3779B97F4A7C15ULL * (snr_idx + 1) + 0xC2B2AE3D27D4EB4FULL * slot;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

}  // namespace phy::sim
