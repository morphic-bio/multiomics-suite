#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace msa::random {

// These transformations preserve the established seeded streams. In particular,
// endpoint rejection must not be replaced by clamping or another distribution.
template<typename Output = double, class Engine>
Output standard_uniform(Engine& engine) {
  const auto lower = Engine::min();
  const auto range = Engine::max() - lower;
  const Output denominator = static_cast<Output>(range) + static_cast<Output>(1);
  for (;;) {
    const Output value = static_cast<Output>(engine() - lower) / denominator;
    if (value < static_cast<Output>(1)) return value;
  }
}

template<typename Output = double, class Engine>
Output standard_exponential(Engine& engine) {
  Output uniform;
  do {
    uniform = standard_uniform<Output>(engine);
  } while (uniform == static_cast<Output>(0));
  return -std::log(uniform);
}

template<typename Output = double, class Engine>
std::pair<Output, Output> standard_normal(Engine& engine) {
  const Output radius = std::sqrt(static_cast<Output>(2) * standard_exponential<Output>(engine));
  const Output angle = static_cast<Output>(6.283185307179586476925286766559005768) *
      standard_uniform<Output>(engine);
  return {radius * std::sin(angle), radius * std::cos(angle)};
}

template<typename Output = int, class Engine>
Output discrete_uniform(Engine& engine, Output bound) {
  if (bound <= 0) throw std::invalid_argument("random bound must be positive");
  using Draw = typename Engine::result_type;
  const Draw lower = Engine::min();
  const Draw range = Engine::max() - lower;
  const Draw unsigned_bound = static_cast<Draw>(bound);
  if (unsigned_bound > range)
    throw std::invalid_argument("random bound exceeds engine range");
  // The established stream rejects the entire last incomplete block, including
  // the engine maximum even when bound is one. Preserve those consumed draws.
  const Draw limit = (range / unsigned_bound) * unsigned_bound;
  Draw draw;
  do {
    draw = engine() - lower;
  } while (draw >= limit);
  return static_cast<Output>(draw % unsigned_bound);
}

template<class Iterator, typename Length, class Engine>
void shuffle(Iterator values, Length length, Engine& engine) {
  for (Length i = 0; i + 1 < length; ++i) {
    const Length other = i + discrete_uniform(engine, length - i);
    std::iter_swap(values + i, values + other);
  }
}

template<class InputIterator, typename Length, class OutputIterator, class Engine>
void sample(InputIterator values, Length length, Length requested,
            OutputIterator output, Engine& engine) {
  if (requested > length) requested = length;
  for (Length remaining = length; remaining > 0 && requested > 0; --remaining, ++values) {
    if (requested == remaining) {
      for (; requested > 0; --requested, ++values, ++output) *output = *values;
      break;
    }
    if (standard_uniform(engine) <= static_cast<double>(requested) / static_cast<double>(remaining)) {
      *output = *values;
      ++output;
      --requested;
    }
  }
}

template<typename Length, class OutputIterator, class Engine>
void sample(Length bound, Length requested, OutputIterator output, Engine& engine) {
  if (requested > bound) requested = bound;
  for (Length i = 0; i < bound && requested > 0; ++i) {
    const Length remaining = bound - i;
    if (requested == remaining) {
      for (; i < bound; ++i, ++output) *output = i;
      break;
    }
    if (standard_uniform(engine) <= static_cast<double>(requested) / static_cast<double>(remaining)) {
      *output = i;
      ++output;
      --requested;
    }
  }
}

}  // namespace msa::random
