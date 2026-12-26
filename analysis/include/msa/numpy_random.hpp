// numpy's legacy generator, numpy.random.RandomState, as the Python packages of the scanpy tool
// chain call it (scikit-learn's check_random_state(seed) returns RandomState(seed); scanpy,
// umap-learn and pynndescent draw from that object), and the three-word generator umap-learn and
// pynndescent seed from it.
//
// Written from numpy's documentation of the legacy generator and its public source (BSD-3-Clause)
// and checked value for value against numpy 1.26.4 through its public interface
// (validation/scanpy_compat/check_numpy_random.py, tests/unit/test_numpy_random.cpp).
//
// numpy.random.default_rng (PCG64) is not here: no step of the RNA chain draws from it.
#pragma once

#include <cstdint>
#include <random>
#include <vector>

namespace msa {

// RandomState(seed) for an integer seed in [0, 2^32): MT19937 initialised by the generator's
// reference routine for one 32-bit seed.
class NumpyRandomState {
 public:
  explicit NumpyRandomState(uint32_t seed);

  // One 32-bit output of the generator.
  uint32_t next_uint32();
  // random_sample(): 53 bits from two outputs, (a >> 5) * 2^26 + (b >> 6), over 2^53. [0, 1)
  double random_sample();
  // uniform(low, high): low + (high - low) * random_sample().
  double uniform(double low, double high);
  // randint(low, high) with the default integer type: an integer in [low, high), by rejection of
  // masked outputs (one 32-bit output per trial when high - 1 - low < 2^32, else two). The call
  // randint(low, high, size) is `size` of these in order.
  int64_t randint(int64_t low, int64_t high);
  // standard_normal(): the polar method on pairs of random_sample(); the second value of a pair
  // is kept and returned by the next call. normal(loc, scale) is loc + scale * standard_normal().
  double standard_normal();
  double normal(double loc, double scale);
  // shuffle(x) of a one-dimensional array: from the last position down, each position i is
  // exchanged with a position drawn in [0, i] by rejection of masked outputs.
  void shuffle(std::vector<int64_t>& x);
  // permutation(n): shuffle of 0 .. n-1.
  std::vector<int64_t> permutation(int64_t n);
  // choice(n, size, replace) with equal probabilities: with replacement, randint(0, n) `size`
  // times; without, the first `size` items of permutation(n).
  std::vector<int64_t> choice(int64_t n, int64_t size, bool replace);

 private:
  uint64_t interval(uint64_t max);
  std::mt19937 engine_;
  bool has_gauss_ = false;
  double gauss_ = 0.0;
};

// The generator of umap-learn and pynndescent (their utils.tau_rand_int): three words held as
// 64-bit integers whose low 32 bits are the state; each draw updates the three words and returns
// their exclusive-or as a signed 32-bit integer.
struct TauRandState {
  int64_t s[3] = {0, 0, 0};
};
// tau_rand_int(state)
int32_t tau_rand_int(TauRandState& state);
// tau_rand(state): |tau_rand_int(state)| / 0x7fffffff as single precision.
float tau_rand(TauRandState& state);
// The three words as the packages draw them: randint(INT32_MIN + 1, INT32_MAX - 1, 3).
TauRandState tau_state_from(NumpyRandomState& random_state);

}  // namespace msa
