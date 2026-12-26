#include "test.hpp"
#include "msa/random.hpp"
#include <cstdint>
#include <limits>
#include <numeric>
#include <random>
#include <vector>

// Frozen values from the former distribution library through its public API.
// No former implementation source is included by these tests.
TEST(random_distribution_frozen_streams) {
  {
    std::mt19937_64 uniform(0), normal(0), discrete(0);
    for (double value : {0x1.4741be2e5a0eep-3, 0x1.fbfa74f87c81fp-1, 0x1.442642fe065d1p-5, 0x1.31ead2079dc80p-1, 0x1.15a66026760e5p-1, 0x1.d440c55fabfd4p-5})
      CHECK_EQ(msa::random::standard_uniform(uniform), value);
    const std::pair<double, double> expected[] = {{-0x1.82fd0012d09aep-4, 0x1.e9ad8ec0eab58p+0}, {-0x1.76199a7df170ap+0, -0x1.0a2a09cc2bc7dp+1}, {0x1.8e2c37e6a8dd1p-2, 0x1.092566ac89252p+0}, {0x1.c58dd8734e7c2p-2, -0x1.b35d13411f74ep-1}};
    for (const auto& value : expected) {
      const auto actual = msa::random::standard_normal(normal);
      CHECK_EQ(actual.first, value.first);
      CHECK_EQ(actual.second, value.second);
    }
    for (int value : {24, 81, 46, 85, 19, 88})
      CHECK_EQ(msa::random::discrete_uniform(discrete, 101), value);
  }
  {
    std::mt19937_64 uniform(1), normal(1), discrete(1);
    for (double value : {0x1.122deafddb438p-3, 0x1.175c928118c7dp-3, 0x1.ce0b479deb991p-2, 0x1.5876015e4d702p-6, 0x1.6751d5cbb3f1ap-2, 0x1.d29d85a57326dp-1})
      CHECK_EQ(msa::random::standard_uniform(uniform), value);
    const std::pair<double, double> expected[] = {{0x1.841511f1310aep+0, 0x1.501709ad7f202p+0}, {0x1.5451a939359d4p-3, 0x1.4027941db59aep+0}, {-0x1.87b06e3dc6996p-1, 0x1.3a806af43fceep+0}, {0x1.1b4ec33fca62cp-1, 0x1.18830c0244837p+0}};
    for (const auto& value : expected) {
      const auto actual = msa::random::standard_normal(normal);
      CHECK_EQ(actual.first, value.first);
      CHECK_EQ(actual.second, value.second);
    }
    for (int value : {11, 61, 18, 43, 41, 77})
      CHECK_EQ(msa::random::discrete_uniform(discrete, 101), value);
  }
  {
    std::mt19937_64 uniform(37), normal(37), discrete(37);
    for (double value : {0x1.f3ca28acaa661p-1, 0x1.4749a1f465f04p-2, 0x1.701746129dc77p-1, 0x1.d56c193ab2330p-1, 0x1.70e600008f710p-2, 0x1.5d7d13222de76p-9})
      CHECK_EQ(msa::random::standard_uniform(uniform), value);
    const std::pair<double, double> expected[] = {{0x1.979c2cd5f6f39p-3, -0x1.7d3808651a188p-4}, {-0x1.9f2933c8188bfp-2, 0x1.6872a0ea11fcep-1}, {0x1.88360a389944fp-6, 0x1.6dc296b41df4ep+0}, {0x1.478fc0880a46ep+0, -0x1.ae87e76d99e51p-1}};
    for (const auto& value : expected) {
      const auto actual = msa::random::standard_normal(normal);
      CHECK_EQ(actual.first, value.first);
      CHECK_EQ(actual.second, value.second);
    }
    for (int value : {72, 69, 2, 11, 13, 8})
      CHECK_EQ(msa::random::discrete_uniform(discrete, 101), value);
  }
}

namespace {
struct Script64 {
  using result_type = uint64_t;
  std::vector<uint64_t> values;
  size_t used = 0;
  static constexpr uint64_t min() { return 0; }
  static constexpr uint64_t max() { return UINT64_MAX; }
  uint64_t operator()() { return values.at(used++); }
};
struct Script7 : Script64 {
  static constexpr uint64_t max() { return 7; }
};
}

TEST(random_distribution_endpoint_draw_order) {
  Script64 uniform{{UINT64_MAX, 0}};
  CHECK_EQ(msa::random::standard_uniform(uniform), 0.0);
  CHECK_EQ(uniform.used, size_t(2));
  Script64 exponential{{UINT64_MAX, 0, 1}};
  CHECK_EQ(msa::random::standard_exponential(exponential), 0x1.62e42fefa39efp+5);
  CHECK_EQ(exponential.used, size_t(3));
  Script7 discrete{{{6, 7, 5, 2}}};
  CHECK_EQ(msa::random::discrete_uniform(discrete, 4), 2);
  CHECK_EQ(discrete.used, size_t(4));
  Script7 one{{{7, 4}}};
  CHECK_EQ(msa::random::discrete_uniform(one, 1), 0);
  CHECK_EQ(one.used, size_t(2));
}

TEST(random_distribution_permutations_and_probability_cut) {
  std::mt19937_64 shuffled(0), sampled(0), expected_state(0);
  std::vector<int> values(12), indices(5);
  std::iota(values.begin(), values.end(), 0);
  msa::random::shuffle(values.begin(), 12, shuffled);
  CHECK((values == std::vector<int>{6, 0, 5, 9, 8, 7, 2, 11, 10, 1, 3, 4}));
  expected_state.discard(11);
  CHECK(shuffled == expected_state);
  msa::random::sample(12, 5, indices.begin(), sampled);
  CHECK((indices == std::vector<int>{0, 2, 5, 10, 11}));
  expected_state.seed(0);
  expected_state.discard(10);
  CHECK(sampled == expected_state);
  std::iota(values.begin(), values.end(), 50);
  sampled.seed(0);
  msa::random::sample(values.begin(), 12, 5, indices.begin(), sampled);
  CHECK((indices == std::vector<int>{50, 52, 55, 60, 61}));
  CHECK(sampled == expected_state);

  // The rounded uniform equals the probability at this cut. The established
  // stream accepts equality, selects the first item and consumes only one draw.
  Script64 cut{{6148914691236516373ULL}};
  int index = -1;
  msa::random::sample(3, 1, &index, cut);
  CHECK_EQ(index, 0);
  CHECK_EQ(cut.used, size_t(1));
  Script64 no_draws{{}};
  msa::random::sample(3, 0, &index, no_draws);
  CHECK_EQ(no_draws.used, size_t(0));
  std::vector<int> all(4, -1);
  msa::random::sample(3, 4, all.begin(), no_draws);
  CHECK((all == std::vector<int>{0, 1, 2, -1}));
  CHECK_EQ(no_draws.used, size_t(0));
}
