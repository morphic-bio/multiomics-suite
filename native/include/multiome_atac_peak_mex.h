// Integration code derived from STAR Suite 6e8385375942d59b25b90b3aa9db0a87b9fefc7a.
// MIT license: see native/STAR-SUITE-LICENSE.
#ifndef MULTIOME_ATAC_PEAK_MEX_H_
#define MULTIOME_ATAC_PEAK_MEX_H_

#include <cstdint>
#include <string>

namespace star {
namespace multiome {

enum class MultiomeAtacPeakMexThresholdMode {
  P_VALUE,
  Q_VALUE
};

enum class MultiomeAtacPeakCallMode {
  FRAG,
  MACS_BED
};

// Permit hooks of a host thread pool (STAR's External domain), with the
// signatures of ChromapPermitHooks. Acquire blocks until a permit is granted
// and returns the wait in ns; release returns it with the work it covered.
// When set, every compute thread of the step holds at most one permit, for
// one batch at a time: each parallel task (a sidecar range, a sort or merge
// slice, a deflate block) takes a permit for its duration, and the calling
// thread holds one for its sequential work and releases it while its tasks
// run. Peak calling is one call that holds the calling thread's permit for
// its duration (RapidMACS's own threads take none). No thread waits for
// another while holding a permit. Unset (the default) means no pool.
typedef uint64_t (*MultiomeAtacPeakMexPermitAcquireFn)(void *hook_ctx);
typedef void (*MultiomeAtacPeakMexPermitReleaseFn)(void *hook_ctx,
                                                   uint64_t wait_ns,
                                                   uint64_t work_units,
                                                   uint64_t work_bytes,
                                                   uint64_t work_ns);

struct MultiomeAtacPeakMexPermitHooks {
  MultiomeAtacPeakMexPermitAcquireFn acquire = nullptr;
  MultiomeAtacPeakMexPermitReleaseFn release = nullptr;
  void *hook_ctx = nullptr;
};

struct MultiomeAtacPeakMexArgs {
  std::string fragments;
  std::string sidecar;
  std::string barcode_translate;
  bool barcode_translate_from_first = false;

  std::string peaks;
  std::string summits_out;
  std::string out_dir;
  std::string metrics_tsv;
  std::string temp_dir;
  std::string keep_intermediates_dir;

  int threads = 1;
  bool call_peaks_from_sidecar = false;
  bool force = false;
  uint64_t max_barcodes = 0;

  MultiomeAtacPeakCallMode peak_call_mode = MultiomeAtacPeakCallMode::FRAG;
  std::string macs_profile;
  MultiomeAtacPeakMexThresholdMode macs3_threshold_mode =
      MultiomeAtacPeakMexThresholdMode::P_VALUE;
  double macs3_pvalue = 1e-5;
  double macs3_qvalue = 0.0;
  int macs3_min_length = 200;
  int macs3_max_gap = 30;
  bool macs3_uint8_counts = true;
  bool macs3_threshold_explicit = false;
  bool macs3_min_length_explicit = false;
  bool macs3_max_gap_explicit = false;

  MultiomeAtacPeakMexPermitHooks permit_hooks;
};

// Returns 0 on success and non-zero on validation or materialization errors.
// This entry point is safe to call after the alignment phase has fully closed
// the AEV1 sidecar and associated chromosome metadata file.
int RunMultiomeAtacPeakMex(const MultiomeAtacPeakMexArgs &args);

}  // namespace multiome
}  // namespace star

#endif  // MULTIOME_ATAC_PEAK_MEX_H_
