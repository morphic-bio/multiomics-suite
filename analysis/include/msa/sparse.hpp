// Sparse and dense matrix types used throughout the analysis layer.
//
// Orientation convention: matrices are cells x features in CSR, as in AnnData's X. The same
// memory is a CSC matrix of features x cells. For feature-major access (one column per
// feature, e.g. per-feature tests), `transpose()` gives CSR features x cells, which is the
// same memory as CSC cells x features. See glm_seam.hpp for the RapidGLM hand-off.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace msa {

// The type a sparse matrix's values are written in. The values are always held as float in
// `data`. The analysis creates and writes float32 matrices only; a packager that copies count
// tables (for example the int64 Velocyto layers of a counts.h5ad) reads them with
// H5ReadOptions::keep_stored_types, or sets the type itself, so that they are written back in
// their own type. A type is only kept when float holds every value exactly (holds_exactly).
enum class StoredType : uint8_t { Float32, Float64, Int8, Int16, Int32, Int64, UInt8, UInt16, UInt32, UInt64 };

// "float32", "int64", ... as numpy names them.
const char* stored_type_name(StoredType t);
// True when v is a value of type t that float holds exactly: for an integer type a whole number
// within the type's range and at most 2^24 in magnitude; for a floating type a value that float
// rounds to itself (or NaN).
bool holds_exactly(StoredType t, double v);

struct CsrMatrix {
  int64_t n_rows = 0;
  int64_t n_cols = 0;
  std::vector<int64_t> indptr;   // n_rows + 1
  std::vector<int32_t> indices;  // column index of each stored value
  std::vector<float> data;
  // Type of the values in a file. Row and column selection, transposition and stacking keep it.
  StoredType stored = StoredType::Float32;

  int64_t nnz() const { return static_cast<int64_t>(indices.size()); }
  bool empty() const { return n_rows == 0 && n_cols == 0; }
  // Checks structural invariants (sorted, in-range indices); throws on violation.
  void validate(const std::string& label) const;
  static CsrMatrix zeros(int64_t rows, int64_t cols);
};

// Row-major dense matrix of doubles (embeddings, loadings).
struct DenseMatrix {
  int64_t rows = 0;
  int64_t cols = 0;
  std::vector<double> values;

  DenseMatrix() = default;
  DenseMatrix(int64_t r, int64_t c, double fill = 0.0) : rows(r), cols(c), values(r * c, fill) {}
  double& at(int64_t r, int64_t c) { return values[r * cols + c]; }
  double at(int64_t r, int64_t c) const { return values[r * cols + c]; }
  const double* row(int64_t r) const { return values.data() + r * cols; }
  double* row(int64_t r) { return values.data() + r * cols; }
};

struct Triplet {
  int64_t row;
  int32_t col;
  float value;
};

// Build CSR from triplets; duplicates are summed; indices sorted within rows.
CsrMatrix csr_from_triplets(int64_t n_rows, int64_t n_cols, std::vector<Triplet> triplets);

CsrMatrix transpose(const CsrMatrix& m);

std::vector<double> row_sums(const CsrMatrix& m);
std::vector<double> col_sums(const CsrMatrix& m);
std::vector<int64_t> row_nnz(const CsrMatrix& m);
std::vector<int64_t> col_nnz(const CsrMatrix& m);

// Keep the listed rows (in the given order).
CsrMatrix select_rows(const CsrMatrix& m, const std::vector<int64_t>& rows);
// Keep the listed columns (in the given order); indices are remapped.
CsrMatrix select_cols(const CsrMatrix& m, const std::vector<int64_t>& cols);

// Horizontally concatenate matrices with the same number of rows. The stacked matrix keeps the
// blocks' stored type when they share one, else it is float32 (also for vstack).
CsrMatrix hstack(const std::vector<const CsrMatrix*>& blocks);
// As hstack, but consumes the blocks: each is freed as soon as it has been copied, so peak
// memory is the result plus one block.
CsrMatrix hstack_consume(std::vector<CsrMatrix>& blocks);
// Vertically concatenate matrices with the same number of columns.
CsrMatrix vstack(const std::vector<const CsrMatrix*>& blocks);

// Dense (rows x k) = m (rows x n) * B (n x k), with B row-major.
DenseMatrix multiply(const CsrMatrix& m, const DenseMatrix& b);
// Dense (n x k) = m^T (n x rows) * B (rows x k).
DenseMatrix multiply_transposed(const CsrMatrix& m, const DenseMatrix& b);

// Binarise stored values in place (x > 0 -> 1).
void binarize(CsrMatrix& m);

}  // namespace msa
