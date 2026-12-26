#include "test.hpp"
#include "msa/glm_seam.hpp"
#include <algorithm>
#include <cstdlib>

#ifdef MSA_WITH_RAPIDGLM
extern "C" int openblas_get_num_threads();
extern "C" void openblas_set_num_threads(int);

TEST(peak_lr_restores_blas_threads) {
  const auto limit = std::getenv("MSA_TEST_MAX_THREADS");
  const int max_test_threads = limit ? std::max(1, std::min(16, std::stoi(limit))) : 16;
  const int original = openblas_get_num_threads();
  struct Restore {
    int threads;
    ~Restore() { openblas_set_num_threads(threads); }
  } restore{original};
  openblas_set_num_threads(std::min(4, max_test_threads));
  const int requested = openblas_get_num_threads();
  CHECK_EQ(requested, std::min(4, max_test_threads));
  std::vector<msa::Triplet> values;
  std::vector<double> depth, group;
  for (int i = 0; i < 40; ++i) {
    values.push_back({i, 0, static_cast<float>(i % 3)});
    depth.push_back(10 + i % 7);
    group.push_back(i % 2);
  }
  const auto counts = msa::csr_from_triplets(40, 1, values);
  for (int threads : {1, std::min(4, max_test_threads), max_test_threads}) {
    const auto result = msa::glm::da_lr(counts, depth, group, threads);
    CHECK_EQ(result.size(), 1u);
    CHECK(result.front().valid);
    CHECK_EQ(openblas_get_num_threads(), requested);
  }
}
#endif
