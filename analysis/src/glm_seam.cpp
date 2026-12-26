#include "msa/glm_seam.hpp"

#include <cmath>
#include <limits>

#include "msa/common.hpp"

#ifdef MSA_WITH_RAPIDGLM
#include <rapidglm/rapidglm.hpp>
#include "rapidglm_da.hpp"
extern "C" void openblas_set_num_threads(int);
extern "C" int openblas_get_num_threads();
extern "C" int openblas_get_parallel();
#endif

namespace msa {
namespace glm {

#ifdef MSA_WITH_RAPIDGLM
namespace {
// The CLI runs stages sequentially. Restore the caller's process-wide BLAS
// setting before a later stage runs, including when the fit throws.
class SingleBlasThread {
  int previous_ = openblas_get_num_threads();
 public:
  SingleBlasThread() { openblas_set_num_threads(1); }
  ~SingleBlasThread() { openblas_set_num_threads(previous_); }
  SingleBlasThread(const SingleBlasThread&) = delete;
  SingleBlasThread& operator=(const SingleBlasThread&) = delete;
};
}
#endif

std::vector<DaTest> da_lr(const CsrMatrix& counts, const std::vector<double>& depth,
                         const std::vector<double>& group, int threads, bool log1p_depth) {
#ifndef MSA_WITH_RAPIDGLM
  fail("LR peak markers require RapidGLM; rebuild with MSA_WITH_RAPIDGLM=ON or use --atac-markers wilcoxon|none");
#else
  counts.validate("DA peak counts");
  if (depth.size() != static_cast<size_t>(counts.n_rows) || group.size() != depth.size() || threads < 1)
    fail("DA: invalid depth/group dimensions or thread budget");
  if (openblas_get_parallel() == 0) fail("RapidGLM requires a thread-safe OpenBLAS build");
  const SingleBlasThread blas_threads;
  rapidglm::Matrix design(counts.n_rows, 2);
  for (size_t i = 0; i < depth.size(); ++i) {
    design(i, 0) = 1;
    design(i, 1) = log1p_depth ? std::log1p(depth[i]) : std::log(std::max(depth[i], 1.0));
  }
  const auto t = transpose(counts);
  rapidglm::SparseCSC peaks;
  peaks.rows = counts.n_rows; peaks.cols = counts.n_cols;
  peaks.column_ptr.assign(t.indptr.begin(), t.indptr.end());
  peaks.row_index.assign(t.indices.begin(), t.indices.end());
  peaks.values.assign(t.data.begin(), t.data.end());
  rapidglm::FitOptions options;
  options.family = rapidglm::Family::binomial;
  const auto tests = da_tests(design, peaks, group, options, threads);
  std::vector<DaTest> out;
  const double missing = std::numeric_limits<double>::quiet_NaN();
  for (const auto& t : tests)
    out.push_back({t.fit.coefficients.size() > 2 ? t.fit.coefficients[2] : missing,
                   t.fit.standard_errors.size() > 2 ? t.fit.standard_errors[2] : missing,
                   t.test.statistic, t.test.p_value, t.adjusted_p, t.test.valid,
                   da_status(t), da_limit(t) ? (t.estimate > 0 ? 1 : -1) : 0});
  return out;
#endif
}

Responses responses_from(const AnnData& mod, const std::string& modality, const std::string& layer) {
  Responses r;
  r.modality = modality;
  const CsrMatrix* m = find_named(mod.layers, layer);
  if (m == nullptr) {
    if (!mod.has_x) fail("modality " + modality + " has no layer " + layer + " and no X");
    m = &mod.X;
    r.layer = "X";
  } else {
    r.layer = layer;
  }
  r.feature_by_cell = transpose(*m);
  r.feature_names = mod.var.index;
  r.cell_names = mod.obs.index;
  return r;
}

Design design_from(const AnnData& mod, const std::vector<std::string>& obs_columns, bool intercept,
                   bool log_depth_covariate) {
  Design d;
  const int64_t n = mod.n_obs();
  std::vector<std::vector<double>> cols;
  if (intercept) {
    cols.emplace_back(n, 1.0);
    d.covariate_names.push_back("intercept");
  }
  for (const auto& name : obs_columns) {
    const Column* c = mod.obs.find(name);
    if (c == nullptr) fail("design: obs column not found: " + name);
    std::vector<double> v(n);
    for (int64_t i = 0; i < n; ++i) {
      switch (c->type) {
        case Column::Type::Float64: v[i] = c->f64[i]; break;
        case Column::Type::Float32: v[i] = c->f32[i]; break;
        case Column::Type::Int64: v[i] = static_cast<double>(c->i64[i]); break;
        case Column::Type::Int32: v[i] = c->i32[i]; break;
        case Column::Type::Bool: v[i] = c->b[i]; break;
        default: fail("design: column " + name + " is not numeric (encode factors before calling)");
      }
    }
    cols.push_back(std::move(v));
    d.covariate_names.push_back(name);
  }
  if (log_depth_covariate) {
    auto depth = row_sums(mod.counts());
    std::vector<double> v(n);
    for (int64_t i = 0; i < n; ++i) v[i] = std::log(std::max(depth[i], 1.0));
    cols.push_back(std::move(v));
    d.covariate_names.push_back("log_depth");
  }
  d.cell_by_covariate = DenseMatrix(n, static_cast<int64_t>(cols.size()));
  for (int64_t i = 0; i < n; ++i)
    for (size_t j = 0; j < cols.size(); ++j) d.cell_by_covariate.at(i, static_cast<int64_t>(j)) = cols[j][i];
  return d;
}

}  // namespace glm
}  // namespace msa
