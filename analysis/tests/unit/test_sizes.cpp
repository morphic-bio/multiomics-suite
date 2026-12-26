#include "msa/sizes.hpp"
#include "test.hpp"
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

TEST(own_sizes_reject_overflow_before_allocation) {
  CHECK(msa::sizes::sum<uint8_t>(100, 155) == 255);
  bool sum_failed = false, product_failed = false, negative_failed = false;
  try { msa::sizes::sum<uint8_t>(255, 1); } catch (const std::overflow_error&) { sum_failed = true; }
  // Each factor must be representable, including when the other factor is zero.
  try { msa::sizes::product<uint8_t>(0, 1000); } catch (const std::overflow_error&) { product_failed = true; }
  try { msa::sizes::create<std::vector<double>>(-1); } catch (const std::overflow_error&) { negative_failed = true; }
  CHECK(sum_failed && product_failed && negative_failed);
  CHECK(msa::sizes::nd_offset<uint64_t>(3, 11, 5, 7, 9) == 751);
}

TEST(own_sizes_preserve_float_conversion_boundaries) {
  CHECK(msa::sizes::from_float<uint8_t>(255.5) == 255);
  CHECK(msa::sizes::from_float<int8_t>(127.5) == 127);
  bool overflow = false, nonfinite = false, negative = false;
  try { msa::sizes::from_float<uint8_t>(256.0); } catch (const std::overflow_error&) { overflow = true; }
  try { msa::sizes::from_float<int>(std::numeric_limits<double>::quiet_NaN()); } catch (const std::range_error&) { nonfinite = true; }
  try { msa::sizes::from_float<int>(-0.5); } catch (const std::out_of_range&) { negative = true; }
  CHECK(overflow && nonfinite && negative);
}
