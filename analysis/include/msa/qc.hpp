// Per-sample mitochondrial outliers, on all input cells before other QC filters.
#pragma once

#include <string>
#include <vector>

#include "msa/value.hpp"

namespace msa {

struct MitoFilterResult {
  std::vector<bool> remove;
  Value record = Value::dict();
};

// MAD uses the normal-consistency factor 1.4826. Remove strictly above the
// threshold; a zero MAD leaves the threshold at the median (no hidden fallback).
// fixed_cutoff < 0 selects median + 3 MAD; a fixed cutoff is for dialect use.
MitoFilterResult mitochondrial_filter(const std::vector<double>& percent,
                                      const std::vector<std::string>& samples,
                                      double fixed_cutoff = -1);

}  // namespace msa
