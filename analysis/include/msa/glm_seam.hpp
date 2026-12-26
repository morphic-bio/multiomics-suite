// Seam for Phase 4: every regression-based test comes from RapidGLM (/data/rapidglm,
// C++ library target `rapidglm`), built by another agent. The analysis layer does not
// implement GLM machinery. It prepares, in the layout RapidGLM consumes:
//   - responses: sparse CSC cells x features, i.e. one compressed column per feature over
//     cells. In memory this is CSR features x cells, which `transpose()` of an AnnData's
//     cells x features CSR produces without densifying;
//   - a dense cell x covariate design (row-major), plus an optional per-cell offset;
//   - the MuData modality the responses came from.
// Phase 4 will call RapidGLM with these structures for logistic-regression differential
// accessibility (log-depth covariate, LR test), pseudobulk NB GLM differential expression,
// perturbation association (SCEPTRE method) and any dose-trend test. Non-GLM statistics
// (Wilcoxon, hypergeometric enrichment, chromVAR) stay in this library.
// Pinned API and ownership: docs/contracts/RAPIDGLM_CONTRACT_20260927.md, revision 2.
#pragma once

#include <string>
#include <vector>

#include "msa/anndata.hpp"

namespace msa {
namespace glm {

struct Responses {
  std::string modality;
  std::string layer;                        // e.g. "counts"
  CsrMatrix feature_by_cell;                // CSR features x cells == CSC cells x features
  std::vector<std::string> feature_names;
  std::vector<std::string> cell_names;
};

struct Design {
  DenseMatrix cell_by_covariate;            // rows = cells, row-major
  std::vector<std::string> covariate_names;
  std::vector<double> offset;               // per cell; empty = none
};

// Responses from a modality's counts layer (or X if the layer is absent).
Responses responses_from(const AnnData& mod, const std::string& modality, const std::string& layer = "counts");

// Design from numeric obs columns; optionally an intercept and log(total counts of the
// modality) as a depth covariate (the Signac/ArchR convention for differential accessibility).
Design design_from(const AnnData& mod, const std::vector<std::string>& obs_columns, bool intercept,
                   bool log_depth_covariate);

struct DaTest {
  double coefficient, standard_error, statistic, pval, padj;
  bool valid;
  std::string status;
  int limit;  // +1/-1: count > 0 only inside/outside the group (status separation_limit); else 0
};

// The caller selects tested peaks but supplies depth from the complete raw assay.
// One common reduced fit per call; RapidGLM owns fitting and parallelism.
// A peak with counts in one arm only has no finite coefficient: its LR comes from
// the limiting likelihood, valid, with missing coefficient and SE.
// The depth covariate is log(max(depth, 1)), or log1p(depth) with log1p_depth.
std::vector<DaTest> da_lr(const CsrMatrix& counts, const std::vector<double>& depth,
                         const std::vector<double>& group, int threads, bool log1p_depth = false);

}  // namespace glm
}  // namespace msa
