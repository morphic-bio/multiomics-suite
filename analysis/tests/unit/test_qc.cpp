#include <limits>

#include "msa/qc.hpp"
#include "test.hpp"

using namespace msa;

TEST(mito_known_median_mad_per_sample) {
  // Different tissue baselines must not affect each other's threshold.
  auto r = mitochondrial_filter({1, 2, 3, 4, 20, 20, 21, 22, 23, 50},
                                {"pbmc", "pbmc", "pbmc", "pbmc", "pbmc",
                                 "k562", "k562", "k562", "k562", "k562"});
  const auto* a = r.record.find("per_sample")->find("pbmc");
  CHECK_NEAR(a->find("median")->as_float(), 3, 1e-12);
  CHECK_NEAR(a->find("mad_raw")->as_float(), 1, 1e-12);
  CHECK_NEAR(a->find("threshold")->as_float(), 7.4478, 1e-12);
  CHECK_NEAR(r.record.find("per_sample")->find("k562")->find("threshold")->as_float(), 26.4478, 1e-12);
  for (size_t i = 0; i < r.remove.size(); ++i) CHECK_EQ(r.remove[i], i == 4 || i == 9);
}

TEST(mito_even_zero_mad_and_boundary) {
  auto even = mitochondrial_filter({0, 2, 4, 6}, {"s", "s", "s", "s"});
  const auto* s = even.record.find("per_sample")->find("s");
  CHECK_NEAR(s->find("median")->as_float(), 3, 1e-12);
  CHECK_NEAR(s->find("mad_raw")->as_float(), 2, 1e-12);
  auto zero = mitochondrial_filter({0, 0, 0, 1, 9}, {"s", "s", "s", "s", "single"});
  CHECK(!zero.remove[0]);
  CHECK(zero.remove[3]);
  CHECK(!zero.remove[4]);
  auto fixed = mitochondrial_filter({19, 20, 21}, {"s", "s", "s"}, 20);
  CHECK(!fixed.remove[1]);
  CHECK(fixed.remove[2]);
}

TEST(mito_rejects_misaligned_or_invalid_inputs) {
  bool threw = false;
  try { mitochondrial_filter({1}, {}); } catch (const std::exception&) { threw = true; }
  CHECK(threw);
  threw = false;
  try { mitochondrial_filter({std::numeric_limits<double>::quiet_NaN()}, {"s"}); }
  catch (const std::exception&) { threw = true; }
  CHECK(threw);
}
