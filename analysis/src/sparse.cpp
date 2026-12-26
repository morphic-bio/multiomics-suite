#include "msa/sparse.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

#include "msa/common.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

namespace msa {

const char* stored_type_name(StoredType t) {
  switch (t) {
    case StoredType::Float32: return "float32";
    case StoredType::Float64: return "float64";
    case StoredType::Int8: return "int8";
    case StoredType::Int16: return "int16";
    case StoredType::Int32: return "int32";
    case StoredType::Int64: return "int64";
    case StoredType::UInt8: return "uint8";
    case StoredType::UInt16: return "uint16";
    case StoredType::UInt32: return "uint32";
    case StoredType::UInt64: return "uint64";
  }
  return "unknown";
}

bool holds_exactly(StoredType t, double v) {
  if (t == StoredType::Float32 || t == StoredType::Float64)
    return std::isnan(v) || static_cast<double>(static_cast<float>(v)) == v;
  if (!(std::abs(v) <= 16777216.0) || v != std::floor(v)) return false;
  switch (t) {
    case StoredType::Int8: return v >= -128.0 && v <= 127.0;
    case StoredType::Int16: return v >= -32768.0 && v <= 32767.0;
    case StoredType::UInt8: return v >= 0.0 && v <= 255.0;
    case StoredType::UInt16: return v >= 0.0 && v <= 65535.0;
    case StoredType::UInt32:
    case StoredType::UInt64: return v >= 0.0;
    default: return true;
  }
}

namespace {
StoredType shared_type(const std::vector<const CsrMatrix*>& blocks) {
  for (auto* b : blocks)
    if (b->stored != blocks[0]->stored) return StoredType::Float32;
  return blocks.empty() ? StoredType::Float32 : blocks[0]->stored;
}
}  // namespace

void CsrMatrix::validate(const std::string& label) const {
  if (static_cast<int64_t>(indptr.size()) != n_rows + 1) fail(label + ": indptr size mismatch");
  if (indptr.front() != 0 || indptr.back() != nnz()) fail(label + ": indptr bounds mismatch");
  if (data.size() != indices.size()) fail(label + ": data/indices size mismatch");
  for (int64_t r = 0; r < n_rows; ++r) {
    if (indptr[r + 1] < indptr[r]) fail(label + ": indptr not monotone");
    for (int64_t k = indptr[r]; k < indptr[r + 1]; ++k) {
      if (indices[k] < 0 || indices[k] >= n_cols) fail(label + ": column index out of range");
      if (k > indptr[r] && indices[k] <= indices[k - 1]) fail(label + ": indices not strictly sorted");
    }
  }
}

CsrMatrix CsrMatrix::zeros(int64_t rows, int64_t cols) {
  CsrMatrix m;
  m.n_rows = rows;
  m.n_cols = cols;
  m.indptr.assign(rows + 1, 0);
  return m;
}

CsrMatrix csr_from_triplets(int64_t n_rows, int64_t n_cols, std::vector<Triplet> t) {
  std::sort(t.begin(), t.end(), [](const Triplet& a, const Triplet& b) {
    return a.row != b.row ? a.row < b.row : a.col < b.col;
  });
  CsrMatrix m;
  m.n_rows = n_rows;
  m.n_cols = n_cols;
  m.indptr.assign(n_rows + 1, 0);
  for (size_t i = 0; i < t.size();) {
    size_t j = i;
    float v = 0.f;
    while (j < t.size() && t[j].row == t[i].row && t[j].col == t[i].col) v += t[j++].value;
    m.indices.push_back(t[i].col);
    m.data.push_back(v);
    m.indptr[t[i].row + 1]++;
    i = j;
  }
  for (int64_t r = 0; r < n_rows; ++r) m.indptr[r + 1] += m.indptr[r];
  return m;
}

CsrMatrix transpose(const CsrMatrix& m) {
  CsrMatrix t;
  t.n_rows = m.n_cols;
  t.n_cols = m.n_rows;
  t.stored = m.stored;
  t.indptr.assign(m.n_cols + 1, 0);
  for (int64_t k = 0; k < m.nnz(); ++k) t.indptr[m.indices[k] + 1]++;
  for (int64_t c = 0; c < m.n_cols; ++c) t.indptr[c + 1] += t.indptr[c];
  t.indices.resize(m.nnz());
  t.data.resize(m.nnz());
  std::vector<int64_t> next(t.indptr.begin(), t.indptr.end() - 1);
  // Row-ordered scatter keeps each output row's indices sorted.
  for (int64_t r = 0; r < m.n_rows; ++r) {
    for (int64_t k = m.indptr[r]; k < m.indptr[r + 1]; ++k) {
      const int64_t pos = next[m.indices[k]]++;
      t.indices[pos] = static_cast<int32_t>(r);
      t.data[pos] = m.data[k];
    }
  }
  return t;
}

std::vector<double> row_sums(const CsrMatrix& m) {
  std::vector<double> s(m.n_rows, 0.0);
#pragma omp parallel for schedule(static)
  for (int64_t r = 0; r < m.n_rows; ++r) {
    double acc = 0.0;
    for (int64_t k = m.indptr[r]; k < m.indptr[r + 1]; ++k) acc += m.data[k];
    s[r] = acc;
  }
  return s;
}

std::vector<double> col_sums(const CsrMatrix& m) {
  std::vector<double> s(m.n_cols, 0.0);
  for (int64_t k = 0; k < m.nnz(); ++k) s[m.indices[k]] += m.data[k];
  return s;
}

std::vector<int64_t> row_nnz(const CsrMatrix& m) {
  std::vector<int64_t> s(m.n_rows);
  for (int64_t r = 0; r < m.n_rows; ++r) s[r] = m.indptr[r + 1] - m.indptr[r];
  return s;
}

std::vector<int64_t> col_nnz(const CsrMatrix& m) {
  std::vector<int64_t> s(m.n_cols, 0);
  for (int64_t k = 0; k < m.nnz(); ++k) s[m.indices[k]]++;
  return s;
}

CsrMatrix select_rows(const CsrMatrix& m, const std::vector<int64_t>& rows) {
  CsrMatrix out;
  out.n_rows = static_cast<int64_t>(rows.size());
  out.n_cols = m.n_cols;
  out.stored = m.stored;
  out.indptr.assign(out.n_rows + 1, 0);
  for (int64_t i = 0; i < out.n_rows; ++i) out.indptr[i + 1] = out.indptr[i] + (m.indptr[rows[i] + 1] - m.indptr[rows[i]]);
  out.indices.resize(out.indptr.back());
  out.data.resize(out.indptr.back());
#pragma omp parallel for schedule(static)
  for (int64_t i = 0; i < out.n_rows; ++i) {
    const int64_t src = m.indptr[rows[i]];
    const int64_t len = m.indptr[rows[i] + 1] - src;
    std::copy(m.indices.begin() + src, m.indices.begin() + src + len, out.indices.begin() + out.indptr[i]);
    std::copy(m.data.begin() + src, m.data.begin() + src + len, out.data.begin() + out.indptr[i]);
  }
  return out;
}

CsrMatrix select_cols(const CsrMatrix& m, const std::vector<int64_t>& cols) {
  std::vector<int32_t> remap(m.n_cols, -1);
  for (size_t j = 0; j < cols.size(); ++j) remap[cols[j]] = static_cast<int32_t>(j);
  bool monotone = std::is_sorted(cols.begin(), cols.end());
  CsrMatrix out;
  out.n_rows = m.n_rows;
  out.n_cols = static_cast<int64_t>(cols.size());
  out.stored = m.stored;
  out.indptr.assign(m.n_rows + 1, 0);
  for (int64_t r = 0; r < m.n_rows; ++r) {
    int64_t c = 0;
    for (int64_t k = m.indptr[r]; k < m.indptr[r + 1]; ++k) c += remap[m.indices[k]] >= 0;
    out.indptr[r + 1] = out.indptr[r] + c;
  }
  out.indices.resize(out.indptr.back());
  out.data.resize(out.indptr.back());
#pragma omp parallel for schedule(static)
  for (int64_t r = 0; r < m.n_rows; ++r) {
    int64_t pos = out.indptr[r];
    for (int64_t k = m.indptr[r]; k < m.indptr[r + 1]; ++k) {
      const int32_t j = remap[m.indices[k]];
      if (j >= 0) {
        out.indices[pos] = j;
        out.data[pos] = m.data[k];
        ++pos;
      }
    }
    if (!monotone) {
      // Sort this row's (index, value) pairs.
      const int64_t a = out.indptr[r], b = out.indptr[r + 1];
      std::vector<std::pair<int32_t, float>> tmp;
      tmp.reserve(b - a);
      for (int64_t k = a; k < b; ++k) tmp.emplace_back(out.indices[k], out.data[k]);
      std::sort(tmp.begin(), tmp.end());
      for (int64_t k = a; k < b; ++k) {
        out.indices[k] = tmp[k - a].first;
        out.data[k] = tmp[k - a].second;
      }
    }
  }
  return out;
}

CsrMatrix hstack(const std::vector<const CsrMatrix*>& blocks) {
  CsrMatrix out;
  if (blocks.empty()) return out;
  out.n_rows = blocks[0]->n_rows;
  out.stored = shared_type(blocks);
  out.indptr.assign(out.n_rows + 1, 0);
  std::vector<int64_t> offsets;
  for (auto* b : blocks) {
    if (b->n_rows != out.n_rows) fail("hstack: row count mismatch");
    offsets.push_back(out.n_cols);
    out.n_cols += b->n_cols;
  }
  for (int64_t r = 0; r < out.n_rows; ++r) {
    int64_t c = 0;
    for (auto* b : blocks) c += b->indptr[r + 1] - b->indptr[r];
    out.indptr[r + 1] = out.indptr[r] + c;
  }
  out.indices.resize(out.indptr.back());
  out.data.resize(out.indptr.back());
#pragma omp parallel for schedule(static)
  for (int64_t r = 0; r < out.n_rows; ++r) {
    int64_t pos = out.indptr[r];
    for (size_t bi = 0; bi < blocks.size(); ++bi) {
      const CsrMatrix* b = blocks[bi];
      for (int64_t k = b->indptr[r]; k < b->indptr[r + 1]; ++k) {
        out.indices[pos] = static_cast<int32_t>(b->indices[k] + offsets[bi]);
        out.data[pos] = b->data[k];
        ++pos;
      }
    }
  }
  return out;
}

CsrMatrix hstack_consume(std::vector<CsrMatrix>& blocks) {
  CsrMatrix out;
  if (blocks.empty()) return out;
  out.n_rows = blocks[0].n_rows;
  out.stored = blocks[0].stored;
  out.indptr.assign(out.n_rows + 1, 0);
  std::vector<int64_t> col_offset;
  for (const auto& b : blocks) {
    if (b.n_rows != out.n_rows) fail("hstack_consume: row count mismatch");
    if (b.stored != out.stored) out.stored = StoredType::Float32;
    col_offset.push_back(out.n_cols);
    out.n_cols += b.n_cols;
    for (int64_t r = 0; r < out.n_rows; ++r) out.indptr[r + 1] += b.indptr[r + 1] - b.indptr[r];
  }
  for (int64_t r = 0; r < out.n_rows; ++r) out.indptr[r + 1] += out.indptr[r];
  out.indices.resize(out.indptr.back());
  out.data.resize(out.indptr.back());
  std::vector<int64_t> fill(out.indptr.begin(), out.indptr.end() - 1);
  for (size_t bi = 0; bi < blocks.size(); ++bi) {
    CsrMatrix& b = blocks[bi];
#pragma omp parallel for schedule(static)
    for (int64_t r = 0; r < out.n_rows; ++r) {
      int64_t pos = fill[r];
      for (int64_t k = b.indptr[r]; k < b.indptr[r + 1]; ++k) {
        out.indices[pos] = static_cast<int32_t>(b.indices[k] + col_offset[bi]);
        out.data[pos] = b.data[k];
        ++pos;
      }
      fill[r] = pos;
    }
    b = CsrMatrix();  // free this block before copying the next
  }
  return out;
}

CsrMatrix vstack(const std::vector<const CsrMatrix*>& blocks) {
  CsrMatrix out;
  if (blocks.empty()) return out;
  out.n_cols = blocks[0]->n_cols;
  out.stored = shared_type(blocks);
  int64_t nnz = 0;
  for (auto* b : blocks) {
    if (b->n_cols != out.n_cols) fail("vstack: column count mismatch");
    out.n_rows += b->n_rows;
    nnz += b->nnz();
  }
  out.indptr.reserve(out.n_rows + 1);
  out.indptr.push_back(0);
  out.indices.reserve(nnz);
  out.data.reserve(nnz);
  for (auto* b : blocks) {
    const int64_t base = out.indptr.back();
    for (int64_t r = 0; r < b->n_rows; ++r) out.indptr.push_back(base + b->indptr[r + 1]);
    out.indices.insert(out.indices.end(), b->indices.begin(), b->indices.end());
    out.data.insert(out.data.end(), b->data.begin(), b->data.end());
  }
  return out;
}

DenseMatrix multiply(const CsrMatrix& m, const DenseMatrix& b) {
  if (b.rows != m.n_cols) fail("multiply: dimension mismatch");
  DenseMatrix out(m.n_rows, b.cols, 0.0);
#pragma omp parallel for schedule(dynamic, 256)
  for (int64_t r = 0; r < m.n_rows; ++r) {
    double* o = out.row(r);
    for (int64_t k = m.indptr[r]; k < m.indptr[r + 1]; ++k) {
      const double v = m.data[k];
      const double* br = b.row(m.indices[k]);
      for (int64_t j = 0; j < b.cols; ++j) o[j] += v * br[j];
    }
  }
  return out;
}

DenseMatrix multiply_transposed(const CsrMatrix& m, const DenseMatrix& b) {
  if (b.rows != m.n_rows) fail("multiply_transposed: dimension mismatch");
  const int nt = num_threads();
  std::vector<DenseMatrix> partial(nt, DenseMatrix(m.n_cols, b.cols, 0.0));
#pragma omp parallel num_threads(nt)
  {
#ifdef _OPENMP
    const int t = omp_get_thread_num();
#else
    const int t = 0;
#endif
    DenseMatrix& acc = partial[t];
#pragma omp for schedule(static)
    for (int64_t r = 0; r < m.n_rows; ++r) {
      const double* br = b.row(r);
      for (int64_t k = m.indptr[r]; k < m.indptr[r + 1]; ++k) {
        const double v = m.data[k];
        double* o = acc.row(m.indices[k]);
        for (int64_t j = 0; j < b.cols; ++j) o[j] += v * br[j];
      }
    }
  }
  DenseMatrix out(m.n_cols, b.cols, 0.0);
  for (auto& p : partial) {
    for (size_t i = 0; i < out.values.size(); ++i) out.values[i] += p.values[i];
  }
  return out;
}

void binarize(CsrMatrix& m) {
  for (auto& v : m.data) v = v > 0.f ? 1.f : 0.f;
}

}  // namespace msa
