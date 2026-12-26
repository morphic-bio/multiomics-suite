#pragma once

#include <string>

#include "msa/anndata.hpp"
#include "msa/value.hpp"

namespace msa {

// Library version, source revision, and pinned dependency versions.
Value build_info();
std::string library_version();

// A small synthetic two-modality MuData (RNA + ATAC peaks) exercising every element type the
// writer supports: sparse X and layers, obs/var columns of each type, obsm, obsp and nested uns.
MuData make_synthetic_mudata(int64_t n_cells, int64_t n_genes, int64_t n_peaks, uint64_t seed);

}  // namespace msa
