#pragma once

#include <algorithm>
#include <cstdint>
#include <exception>
#include <limits>
#include <stdexcept>
#include <thread>
#include <vector>

namespace msa::workers {
namespace detail {

template<bool Nothrow, bool OpenMP, class Run>
void execute(int workers, Run& run) {
  if (workers <= 0) return;
  if (workers == 1) {
    run(0);
    return;
  }
  std::vector<std::exception_ptr> errors(Nothrow ? 0 : workers);
  auto work = [&](int worker) {
    if constexpr (Nothrow) {
      run(worker);
    } else {
      try {
        run(worker);
      } catch (...) {
        errors[worker] = std::current_exception();
      }
    }
  };
#ifdef _OPENMP
  if constexpr (OpenMP) {
#pragma omp parallel for num_threads(workers) schedule(static)
    for (int worker = 0; worker < workers; ++worker) work(worker);
  } else
#endif
  {
    std::vector<std::thread> pool;
    pool.reserve(workers - 1);
    try {
      for (int worker = 1; worker < workers; ++worker) pool.emplace_back(work, worker);
      work(0);
    } catch (...) {
      for (auto& thread : pool) thread.join();
      throw;
    }
    for (auto& thread : pool) thread.join();
  }
  if constexpr (!Nothrow) {
    // Preserve the first failing worker's original exception, independent of
    // which worker completed first, after every worker has finished.
    for (auto& error : errors) if (error) std::rethrow_exception(error);
  }
}

}  // namespace detail

template<typename Task>
int sanitize_num_workers(int requested, Task tasks) {
  if (tasks <= 0) return 0;
  if (requested <= 0) return 1;
  return static_cast<uintmax_t>(tasks) < static_cast<uintmax_t>(requested)
      ? static_cast<int>(tasks) : requested;
}

template<bool Nothrow = false, typename Task, class Run>
int parallelize_range(int requested, Task tasks, Run run) {
  const int workers = sanitize_num_workers(requested, tasks);
  if (workers == 0) return 0;
  const Task base = tasks / static_cast<Task>(workers);
  const int extra = static_cast<int>(tasks % static_cast<Task>(workers));
  auto range = [&](int worker) {
    const Task start = static_cast<Task>(worker) * base +
        static_cast<Task>(std::min(worker, extra));
    const Task length = base + (worker < extra ? 1 : 0);
    run(worker, start, length);
  };
#if defined(_OPENMP) && !defined(SUBPAR_NO_OPENMP_RANGE)
  detail::execute<Nothrow, true>(workers, range);
#else
  detail::execute<Nothrow, false>(workers, range);
#endif
  return workers;
}

template<bool Nothrow = false, typename Task, class Run>
void parallelize_simple(Task tasks, Run run) {
  if (tasks <= 0) return;
  if (static_cast<uintmax_t>(tasks) > static_cast<uintmax_t>(std::numeric_limits<int>::max()))
    throw std::overflow_error("worker count exceeds integer range");
  const int workers = static_cast<int>(tasks);
  auto task = [&](int worker) { run(static_cast<Task>(worker)); };
#if defined(_OPENMP) && !defined(SUBPAR_NO_OPENMP_SIMPLE)
  detail::execute<Nothrow, true>(workers, task);
#else
  detail::execute<Nothrow, false>(workers, task);
#endif
}

template<typename Task, class Run>
void parallelize(int workers, Task tasks, Run run) {
  parallelize_range(workers, tasks, run);
}

}  // namespace msa::workers
