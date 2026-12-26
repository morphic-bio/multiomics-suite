#include "test.hpp"
#include "../../src/kmeans_refinement.hpp"
#include <cstdint>
#include <limits>
using namespace msa;
TEST(kmeans_owned_retains_frozen_partition_and_centers) {
  const double points[] = {0,2,10};
  const auto result = centroids::compute({3,1,points},2,23,1);
  CHECK(result.clusters == std::vector<int>({0,0,1}));
  CHECK(result.centers == std::vector<double>({1,10}));
  CHECK(result.details.sizes == std::vector<int>({2,1}));
  CHECK_EQ(result.details.iterations,1);
  CHECK_EQ(result.details.status,0);
}
TEST(kmeans_weighted_choice_rejects_zero_weight_at_the_boundary) {
  struct Draws {
    using result_type = uint64_t;
    int calls = 0;
    static constexpr result_type min() { return 0; }
    static constexpr result_type max() { return std::numeric_limits<result_type>::max(); }
    result_type operator()() { return calls++ == 0 ? 0 : max()/2; }
  } draws;
  const int selected = centroids::weighted_choice(std::vector<double>{0,1,2},std::vector<double>{0,1,1},draws);
  CHECK_EQ(selected,1);CHECK_EQ(draws.calls,2);
}
