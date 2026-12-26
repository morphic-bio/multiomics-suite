// numpy's legacy RandomState and the three-word generator of umap-learn and pynndescent.
// See include/msa/numpy_random.hpp. Compiled without fused multiply-add (analysis/CMakeLists.txt)
// so that low + range * u is one multiplication and one addition, as in numpy's build.
#include "msa/numpy_random.hpp"

#include <cmath>
#include <numeric>

#include "msa/common.hpp"

namespace msa {

NumpyRandomState::NumpyRandomState(uint32_t seed) : engine_(seed) {}

uint32_t NumpyRandomState::next_uint32() { return static_cast<uint32_t>(engine_()); }

double NumpyRandomState::random_sample() {
  const uint32_t a = next_uint32() >> 5;
  const uint32_t b = next_uint32() >> 6;
  return (a * 67108864.0 + b) / 9007199254740992.0;
}

double NumpyRandomState::uniform(double low, double high) {
  const double range = high - low;
  const double u = random_sample();
  return low + range * u;
}

namespace {
uint64_t smear(uint64_t mask) {
  mask |= mask >> 1;
  mask |= mask >> 2;
  mask |= mask >> 4;
  mask |= mask >> 8;
  mask |= mask >> 16;
  mask |= mask >> 32;
  return mask;
}
}  // namespace

int64_t NumpyRandomState::randint(int64_t low, int64_t high) {
  if (high <= low) fail("NumpyRandomState::randint: high must be greater than low");
  const uint64_t range = static_cast<uint64_t>(high) - 1u - static_cast<uint64_t>(low);
  const uint64_t offset = static_cast<uint64_t>(low);
  if (range == 0) return low;
  uint64_t value;
  if (range <= 0xFFFFFFFFull) {
    if (range == 0xFFFFFFFFull) {
      value = next_uint32();
    } else {
      const uint32_t mask = static_cast<uint32_t>(smear(range));
      do {
        value = next_uint32() & mask;
      } while (value > range);
    }
  } else if (range == 0xFFFFFFFFFFFFFFFFull) {
    const uint64_t hi = next_uint32();
    value = (hi << 32) | next_uint32();
  } else {
    const uint64_t mask = smear(range);
    do {
      const uint64_t hi = next_uint32();
      value = ((hi << 32) | next_uint32()) & mask;
    } while (value > range);
  }
  return static_cast<int64_t>(offset + value);
}

double NumpyRandomState::standard_normal() {
  if (has_gauss_) {
    const double kept = gauss_;
    has_gauss_ = false;
    gauss_ = 0.0;
    return kept;
  }
  double x1, x2, r2;
  do {
    x1 = 2.0 * random_sample() - 1.0;
    x2 = 2.0 * random_sample() - 1.0;
    r2 = x1 * x1 + x2 * x2;
  } while (r2 >= 1.0 || r2 == 0.0);
  const double f = std::sqrt(-2.0 * std::log(r2) / r2);
  gauss_ = f * x1;
  has_gauss_ = true;
  return f * x2;
}

double NumpyRandomState::normal(double loc, double scale) {
  const double z = standard_normal();
  return loc + scale * z;
}

uint64_t NumpyRandomState::interval(uint64_t max) {
  if (max == 0) return 0;
  const uint64_t mask = smear(max);
  uint64_t value;
  if (max <= 0xFFFFFFFFull) {
    while ((value = (next_uint32() & mask)) > max) {
    }
  } else {
    for (;;) {
      const uint64_t hi = next_uint32();
      value = ((hi << 32) | next_uint32()) & mask;
      if (value <= max) break;
    }
  }
  return value;
}

void NumpyRandomState::shuffle(std::vector<int64_t>& x) {
  for (int64_t i = static_cast<int64_t>(x.size()) - 1; i >= 1; --i) {
    const uint64_t j = interval(static_cast<uint64_t>(i));
    std::swap(x[i], x[j]);
  }
}

std::vector<int64_t> NumpyRandomState::permutation(int64_t n) {
  std::vector<int64_t> x(static_cast<size_t>(n));
  std::iota(x.begin(), x.end(), int64_t{0});
  shuffle(x);
  return x;
}

std::vector<int64_t> NumpyRandomState::choice(int64_t n, int64_t size, bool replace) {
  if (replace) {
    std::vector<int64_t> out(static_cast<size_t>(size));
    for (auto& v : out) v = randint(0, n);
    return out;
  }
  if (size > n) fail("NumpyRandomState::choice: cannot take a larger sample than the population without replacement");
  std::vector<int64_t> p = permutation(n);
  p.resize(static_cast<size_t>(size));
  return p;
}

int32_t tau_rand_int(TauRandState& state) {
  // The words are signed 64-bit integers, as in the packages: a negative word keeps its upper
  // bits through the right shifts, which is part of the sequence they produce.
  auto shl = [](int64_t v, int k) { return static_cast<int64_t>(static_cast<uint64_t>(v) << k); };
  int64_t* s = state.s;
  s[0] = (shl(s[0] & 4294967294LL, 12) & 0xFFFFFFFFLL) ^ (((shl(s[0], 13) & 0xFFFFFFFFLL) ^ s[0]) >> 19);
  s[1] = (shl(s[1] & 4294967288LL, 4) & 0xFFFFFFFFLL) ^ (((shl(s[1], 2) & 0xFFFFFFFFLL) ^ s[1]) >> 25);
  s[2] = (shl(s[2] & 4294967280LL, 17) & 0xFFFFFFFFLL) ^ (((shl(s[2], 3) & 0xFFFFFFFFLL) ^ s[2]) >> 11);
  return static_cast<int32_t>(static_cast<uint32_t>(static_cast<uint64_t>(s[0] ^ s[1] ^ s[2])));
}

float tau_rand(TauRandState& state) {
  const int32_t integer = tau_rand_int(state);
  return static_cast<float>(std::fabs(static_cast<double>(integer) / 2147483647.0));
}

TauRandState tau_state_from(NumpyRandomState& random_state) {
  TauRandState t;
  for (int i = 0; i < 3; ++i) t.s[i] = random_state.randint(-2147483647LL, 2147483646LL);
  return t;
}

}  // namespace msa
