#pragma once
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace msa::sizes {
template<typename Integer, Integer Maximum>
struct Attestation {
  Integer value;
  explicit constexpr Attestation(Integer x) : value(x) {}
};
template<typename Value> constexpr auto get_value(Value x) { return x; }
template<typename Integer, Integer Maximum>
constexpr Integer get_value(Attestation<Integer, Maximum> x) { return x.value; }
template<typename Value> struct Maximum {
  static constexpr auto value = std::numeric_limits<Value>::max();
};
template<typename Integer, Integer Limit> struct Maximum<Attestation<Integer, Limit>> {
  static constexpr auto value = Limit;
};
template<typename Value> constexpr auto get_max() { return Maximum<Value>::value; }
template<typename Value> constexpr auto as_unsigned(Value x) {
  const auto raw = get_value(x);
  return static_cast<std::make_unsigned_t<decltype(raw)>>(raw);
}
// Size comparisons take nonnegative values. Preserve the public interface's
// unsigned comparison rule across integer widths.
template<typename Left, typename Right> constexpr bool is_less_than(Left x, Right y) {
  return as_unsigned(x) < as_unsigned(y);
}
template<typename Left, typename Right> constexpr bool is_equal(Left a, Right b) {
  return !is_less_than(a, b) && !is_less_than(b, a);
}
template<typename Left, typename Right> constexpr bool is_less_than_or_equal(Left a, Right b) { return !is_less_than(b, a); }
template<typename Left, typename Right> constexpr bool is_greater_than(Left a, Right b) { return is_less_than(b, a); }
template<typename Left, typename Right> constexpr bool is_greater_than_or_equal(Left a, Right b) { return !is_less_than(a, b); }

template<typename First, typename Second> constexpr auto min(First first, Second second) {
  using A = decltype(get_value(first));
  using B = decltype(get_value(second));
  using Result = std::conditional_t<(std::numeric_limits<A>::digits <= std::numeric_limits<B>::digits), A, B>;
  return is_less_than(first, second) ? static_cast<Result>(get_value(first)) : static_cast<Result>(get_value(second));
}
template<typename First, typename Second> constexpr auto max(First first, Second second) {
  using A = decltype(get_value(first));
  using B = decltype(get_value(second));
  using Result = std::conditional_t<(std::numeric_limits<A>::digits >= std::numeric_limits<B>::digits), A, B>;
  return is_less_than(first, second) ? static_cast<Result>(get_value(second)) : static_cast<Result>(get_value(first));
}

template<typename Dest, typename Value> constexpr bool check_overflow(Value x) {
  const auto value = get_value(x);
  bool negative = false;
  if constexpr (std::is_signed_v<decltype(value)>) negative = value < 0;
  if (negative || static_cast<uintmax_t>(value) > static_cast<uintmax_t>(std::numeric_limits<Dest>::max()))
    throw std::overflow_error("overflow detected when casting size-like values in sanisizer");
  return false;
}
template<typename Dest, typename Value> constexpr auto can_cast(Value x) {
  check_overflow<Dest>(x);
  return get_value(x);
}
template<typename Dest, typename Value> constexpr Dest cast(Value x) { return static_cast<Dest>(can_cast<Dest>(x)); }
template<typename Dest, typename Value> constexpr Dest cap(Value x) {
  const auto value = get_value(x);
  return is_less_than(value, std::numeric_limits<Dest>::max()) ? static_cast<Dest>(value) : std::numeric_limits<Dest>::max();
}
template<typename Limit, Limit Bound, typename Value> constexpr auto attest_max(Value x) {
  using Integer = decltype(get_value(x));
  constexpr uintmax_t input_max = static_cast<uintmax_t>(get_max<Value>());
  constexpr uintmax_t bound = static_cast<uintmax_t>(Bound);
  constexpr Integer chosen = static_cast<Integer>(bound < input_max ? bound : input_max);
  return Attestation<Integer, chosen>(get_value(x));
}
template<typename Limit, typename Value> constexpr auto attest_max_by_type(Value x) {
  return attest_max<Limit, std::numeric_limits<Limit>::max()>(x);
}
template<typename Container, typename Value> constexpr auto as_size_type(Value x) {
  using Size = decltype(std::declval<Container>().size());
  return cast<Size>(x);
}
template<typename Container, typename Value, typename... Args>
Container create(Value x, Args&&... args) { return Container(as_size_type<Container>(x), std::forward<Args>(args)...); }
template<typename Container, typename Value, typename... Args>
void resize(Container& target, Value x, Args&&... args) { target.resize(as_size_type<Container>(x), std::forward<Args>(args)...); }
template<typename Container, typename Value> void reserve(Container& target, Value x) { target.reserve(as_size_type<Container>(x)); }

template<typename Dest, typename First, typename... Rest> constexpr Dest sum(First first, Rest... rest) {
  Dest total = cast<Dest>(first);
  auto append = [&](auto input) {
    const Dest value = cast<Dest>(input);
    if (value > std::numeric_limits<Dest>::max() - total)
      throw std::overflow_error("overflow detected in sanisizer::sum");
    total += value;
  };
  (append(rest), ...);
  return total;
}
template<typename Dest, typename First, typename... Rest> constexpr Dest product(First first, Rest... rest) {
  Dest total = cast<Dest>(first);
  auto append = [&](auto input) {
    const Dest value = cast<Dest>(input);
    if (value != 0 && total > std::numeric_limits<Dest>::max() / value)
      throw std::overflow_error("overflow detected in sanisizer::product");
    total *= value;
  };
  (append(rest), ...);
  return total;
}
template<typename Dest, typename First, typename... Rest> constexpr Dest sum_unsafe(First first, Rest... rest) {
  Dest total = static_cast<Dest>(get_value(first));
  ((total += static_cast<Dest>(get_value(rest))), ...);
  return total;
}
template<typename Dest, typename First, typename... Rest> constexpr Dest product_unsafe(First first, Rest... rest) {
  Dest total = static_cast<Dest>(get_value(first));
  ((total *= static_cast<Dest>(get_value(rest))), ...);
  return total;
}
template<typename Size, typename Last> constexpr Size nd_offset(Last value) { return static_cast<Size>(get_value(value)); }
template<typename Size, typename First, typename Extent, typename Next, typename... Rest>
constexpr Size nd_offset(First first, Extent extent, Next next, Rest... rest) {
  return static_cast<Size>(get_value(first)) + static_cast<Size>(get_value(extent)) * nd_offset<Size>(next, rest...);
}
template<typename Float> int required_bits_for_float(Float value) {
  int exponent = 0;
  std::frexp(value, &exponent);
  return exponent;
}
template<typename Integer, typename Float> Integer from_float(Float value) {
  if (!std::isfinite(value)) throw std::range_error("invalid conversion of non-finite value in sanisizer::from_float");
  if (value < 0) throw std::out_of_range("negative input value in sanisizer::from_float");
  if (required_bits_for_float(value) > std::numeric_limits<Integer>::digits)
    throw std::overflow_error("overflow detected in sanisizer::from_float");
  return static_cast<Integer>(value);
}
template<typename Float, typename Integer> Float to_float(Integer input) {
  const auto value = get_value(input);
  const Float output = static_cast<Float>(value);
  if (static_cast<long double>(output) != static_cast<long double>(value))
    throw std::overflow_error("integer cannot be represented exactly in floating point");
  return output;
}
}  // namespace msa::sizes
