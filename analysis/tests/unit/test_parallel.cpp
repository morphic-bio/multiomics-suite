#include "test.hpp"
#include "msa/parallel.hpp"

#include <cstdint>
#include <stdexcept>
#include <tuple>
#include <vector>

// Frozen public-API worker ranges; they determine reduction and seeded-work
// ownership in the remaining neighbor/layout callers.
TEST(worker_ranges_preserve_partition_and_empty_input) {
  using Row = std::tuple<int, int, int>;
  std::vector<Row> actual(3);
  const int used = msa::workers::parallelize_range(3, 10, [&](int w, int start, int length) {
    actual.at(w) = Row{w, start, length};
  });
  CHECK_EQ(used, 3);
  CHECK((actual == std::vector<Row>{{0, 0, 4}, {1, 4, 3}, {2, 7, 3}}));
  int called = 0;
  CHECK_EQ(msa::workers::parallelize_range(3, 0, [&](int, int, int) { ++called; }), 0);
  CHECK_EQ(called, 0);
  CHECK_EQ(msa::workers::sanitize_num_workers(20, 3), 3);
  CHECK_EQ(msa::workers::sanitize_num_workers(-1, 3), 1);
  CHECK_EQ(msa::workers::parallelize_range(-1, 3, [&](int w, int start, int length) {
    CHECK_EQ(w, 0);
    CHECK_EQ(start, 0);
    CHECK_EQ(length, 3);
    ++called;
  }), 1);
  CHECK_EQ(called, 1);
}

TEST(worker_ranges_preserve_large_integer_precision) {
  using Row = std::pair<uint64_t, uint64_t>;
  const uint64_t tasks = (uint64_t(1) << 60) + 7;
  std::vector<Row> actual(12);
  CHECK_EQ(msa::workers::parallelize_range(12, tasks,
      [&](int w, uint64_t start, uint64_t length) { actual.at(w) = {start, length}; }), 12);
  CHECK((actual.front() == Row{0, 96076792050570582ULL}));
  CHECK((actual.at(6) == Row{576460752303423492ULL, 96076792050570582ULL}));
  CHECK((actual.back() == Row{1056844712556276402ULL, 96076792050570581ULL}));
  uint64_t total = 0;
  for (const auto& row : actual) {
    CHECK_EQ(row.first, total);
    total += row.second;
  }
  CHECK_EQ(total, tasks);
}

TEST(workers_finish_before_rethrowing_first_worker_exception) {
  std::vector<int> completed(4);
  bool caught = false;
  try {
    msa::workers::parallelize_simple(4, [&](int worker) {
      completed.at(worker) = 1;
      if (worker == 1) throw std::out_of_range("first");
      if (worker == 2) throw std::logic_error("second");
    });
  } catch (const std::out_of_range& error) {
    caught = true;
    CHECK_EQ(std::string(error.what()), std::string("first"));
  }
  CHECK(caught);
  CHECK((completed == std::vector<int>{1, 1, 1, 1}));
}
