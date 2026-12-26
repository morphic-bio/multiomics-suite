// Runs the ATAC peak/MEX step without a permit pool and under a counting pool,
// on the same inputs, and checks the permit rules of
// MultiomeAtacPeakMexPermitHooks: the outputs are identical, no thread takes a
// second permit while it holds one, every acquire is released, no permit is
// held at the end, and the pool is never exceeded. A pool of one permit
// finishes only if no thread waits for another while holding a permit, so a
// deadlock ends the probe through the alarm.
//
// usage: peak_mex_permit_probe <sidecar> <peaks|-> <out dir> <threads> <pool size>
// With "-" for peaks the step calls peaks from the sidecar (RapidMACS).
#include "multiome_atac_peak_mex.h"

#include <condition_variable>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iterator>
#include <mutex>
#include <sstream>
#include <string>
#include <vector>
#include <unistd.h>

namespace {

struct Pool {
  std::mutex mutex;
  std::condition_variable cv;
  int capacity = 1;
  int in_use = 0;
  int max_in_use = 0;
  uint64_t acquires = 0;
  uint64_t releases = 0;
  uint64_t nested = 0;
  uint64_t unmatched = 0;
};

thread_local int t_held = 0;

uint64_t PoolAcquire(void *ctx) {
  Pool &pool = *static_cast<Pool *>(ctx);
  std::unique_lock<std::mutex> lock(pool.mutex);
  if (t_held != 0) {
    ++pool.nested;
  }
  pool.cv.wait(lock, [&pool]() { return pool.in_use < pool.capacity; });
  ++pool.in_use;
  ++pool.acquires;
  if (pool.in_use > pool.max_in_use) {
    pool.max_in_use = pool.in_use;
  }
  ++t_held;
  return 0;
}

void PoolRelease(void *ctx, uint64_t, uint64_t, uint64_t, uint64_t) {
  Pool &pool = *static_cast<Pool *>(ctx);
  {
    std::lock_guard<std::mutex> lock(pool.mutex);
    if (t_held == 0 || pool.in_use == 0) {
      ++pool.unmatched;
    } else {
      --t_held;
      --pool.in_use;
    }
    ++pool.releases;
  }
  pool.cv.notify_all();
}

bool ReadFile(const std::string &path, std::string *out) {
  std::ifstream in(path.c_str(), std::ios::binary);
  if (!in) {
    return false;
  }
  out->assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
  return true;
}

star::multiome::MultiomeAtacPeakMexArgs Args(const std::string &sidecar,
                                             const std::string &peaks,
                                             const std::string &dir, int threads) {
  star::multiome::MultiomeAtacPeakMexArgs args;
  args.sidecar = sidecar;
  args.out_dir = dir + "/peak_mex";
  args.metrics_tsv = dir + "/atac_metrics.tsv";
  args.threads = threads;
  if (peaks == "-") {
    args.call_peaks_from_sidecar = true;
    args.peaks = dir + "/atac_peaks.narrowPeak";
    args.summits_out = dir + "/atac_summits.bed";
    args.temp_dir = dir;
  } else {
    args.peaks = peaks;
  }
  return args;
}

}  // namespace

int main(int argc, char **argv) {
  if (argc != 6) {
    std::cerr << "usage: peak_mex_permit_probe <sidecar> <peaks|-> <out dir> "
                 "<threads> <pool size>\n";
    return 2;
  }
  const std::string sidecar = argv[1], peaks = argv[2], out = argv[3];
  const int threads = std::atoi(argv[4]);
  const int capacity = std::atoi(argv[5]);
  if (threads < 1 || capacity < 1) {
    std::cerr << "threads and pool size must be positive\n";
    return 2;
  }
  alarm(600);

  const std::string plain_dir = out + "/plain", pooled_dir = out + "/pooled";
  if (star::multiome::RunMultiomeAtacPeakMex(Args(sidecar, peaks, plain_dir, threads)) != 0) {
    std::cerr << "FAIL: the step without a pool failed\n";
    return 1;
  }
  Pool pool;
  pool.capacity = capacity;
  star::multiome::MultiomeAtacPeakMexArgs pooled = Args(sidecar, peaks, pooled_dir, threads);
  pooled.permit_hooks.acquire = PoolAcquire;
  pooled.permit_hooks.release = PoolRelease;
  pooled.permit_hooks.hook_ctx = &pool;
  if (star::multiome::RunMultiomeAtacPeakMex(pooled) != 0) {
    std::cerr << "FAIL: the step under the pool failed\n";
    return 1;
  }

  std::vector<std::string> files = {"peak_mex/features.tsv.gz", "peak_mex/barcodes.tsv.gz",
                                    "peak_mex/matrix.mtx.gz", "atac_metrics.tsv"};
  if (peaks == "-") {
    files.push_back("atac_peaks.narrowPeak");
    files.push_back("atac_summits.bed");
  }
  bool ok = true;
  for (const std::string &name : files) {
    std::string a, b;
    if (!ReadFile(plain_dir + "/" + name, &a) || !ReadFile(pooled_dir + "/" + name, &b)) {
      std::cerr << "FAIL: missing output " << name << "\n";
      ok = false;
    } else if (a != b) {
      std::cerr << "FAIL: " << name << " differs between the two runs\n";
      ok = false;
    }
  }
  std::cout << "threads=" << threads << " pool=" << capacity << " acquires=" << pool.acquires
            << " releases=" << pool.releases << " max_in_use=" << pool.max_in_use
            << " nested=" << pool.nested << " unmatched=" << pool.unmatched
            << " in_use_at_end=" << pool.in_use << "\n";
  if (pool.acquires == 0 || pool.acquires != pool.releases || pool.nested != 0 ||
      pool.unmatched != 0 || pool.in_use != 0 || pool.max_in_use > capacity) {
    std::cerr << "FAIL: permit rules violated\n";
    ok = false;
  }
  return ok ? 0 : 1;
}
