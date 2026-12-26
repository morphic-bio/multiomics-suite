// The one-dimensional LOESS and small LINPACK kernels, adapted from the
// explicitly allowed scikit-misc 0.5.2 source. BSD-3-Clause and AT&T notices
// remain under analysis/licenses/. Keep the arithmetic and selection order.
#include "loess_local.hpp"
#include "msa/common.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>
#include <cblas.h>

namespace msa {
namespace {
constexpr int pitch = 15;
using Small = std::array<double, pitch * pitch>;
double& at(Small& a, int row, int col) { return a[row - 1 + (col - 1) * pitch]; }
double* column(Small& a, int row, int col) { return &at(a, row, col); }
void select_neighbors(int n, int k, const std::vector<double>& distance, std::vector<int>& psi) {
  auto p = [&](int i) -> int& { return psi[i - 1]; };
  auto d = [&](int i) { return distance[p(i) - 1]; };
  int left = 1, right = n;
  while (left < right) {
    const double pivot = d(k);
    int i = left, j = right;
    std::swap(p(left), p(k));
    if (pivot < d(right)) std::swap(p(left), p(right));
    while (i < j) {
      std::swap(p(i), p(j));
      ++i; --j;
      while (d(i) < pivot) ++i;
      while (pivot < d(j)) --j;
    }
    if (d(left) == pivot) std::swap(p(left), p(j));
    else { ++j; std::swap(p(right), p(j)); }
    if (j <= k) left = j + 1;
    if (k <= j) right = j - 1;
  }
}
void qr_three(std::vector<double>& matrix, int n, std::array<double, 3>& auxiliary) {
  auto col = [&](int row, int column) { return matrix.data() + row - 1 + (column - 1) * n; };
  for (int l = 1; l <= 3; ++l) {
    auxiliary[l - 1] = 0;
    if (l == n) continue;
    double norm = cblas_dnrm2(n - l + 1, col(l, l), 1);
    if (norm == 0) continue;
    if (*col(l, l) != 0) norm = std::copysign(norm, *col(l, l));
    cblas_dscal(n - l + 1, 1.0 / norm, col(l, l), 1);
    *col(l, l) = 1.0 + *col(l, l);
    for (int j = l + 1; j <= 3; ++j) {
      const double t = -cblas_ddot(n - l + 1, col(l, l), 1, col(l, j), 1) / *col(l, l);
      cblas_daxpy(n - l + 1, t, col(l, l), 1, col(l, j), 1);
    }
    auxiliary[l - 1] = *col(l, l);
    *col(l, l) = -norm;
  }
}
void apply_qt(std::vector<double>& matrix, int n, const std::array<double, 3>& auxiliary, std::vector<double>& response) {
  for (int j = 1; j <= std::min(3, n - 1); ++j) if (auxiliary[j - 1] != 0) {
    double* x = matrix.data() + j - 1 + (j - 1) * n;
    const double saved = *x;
    *x = auxiliary[j - 1];
    const double t = -cblas_ddot(n - j + 1, x, 1, response.data() + j - 1, 1) / *x;
    cblas_daxpy(n - j + 1, t, x, 1, response.data() + j - 1, 1);
    *x = saved;
  }
}
// Fixed 3x3, both singular-vector sets, with the original rounded tests and
// thirty-iteration limit. The input and left-vector storage intentionally alias.
int svd_three(Small& u, Small& v, std::array<double, 4>& s) {
  std::array<double, 4> e{};
  std::array<double, 3> work{};
  for (int l = 1; l <= 2; ++l) {
    s[l] = cblas_dnrm2(4 - l, column(u, l, l), 1);
    if (s[l] != 0) {
      if (at(u, l, l) != 0) s[l] = std::copysign(s[l], at(u, l, l));
      cblas_dscal(4 - l, 1.0 / s[l], column(u, l, l), 1);
      at(u, l, l) = 1.0 + at(u, l, l);
    }
    s[l] = -s[l];
    for (int j = l + 1; j <= 3; ++j) {
      if (s[l] != 0) {
        const double t = -cblas_ddot(4 - l, column(u, l, l), 1, column(u, l, j), 1) / at(u, l, l);
        cblas_daxpy(4 - l, t, column(u, l, l), 1, column(u, l, j), 1);
      }
      e[j] = at(u, l, j);
    }
    if (l == 1) {
      e[l] = cblas_dnrm2(3 - l, e.data() + l + 1, 1);
      if (e[l] != 0) {
        if (e[l + 1] != 0) e[l] = std::copysign(e[l], e[l + 1]);
        cblas_dscal(3 - l, 1.0 / e[l], e.data() + l + 1, 1);
        e[l + 1] = 1.0 + e[l + 1];
      }
      e[l] = -e[l];
      if (e[l] != 0) {
        std::fill(work.begin(), work.end(), 0.0);
        for (int j = l + 1; j <= 3; ++j) cblas_daxpy(3 - l, e[j], column(u, l + 1, j), 1, work.data() + l, 1);
        for (int j = l + 1; j <= 3; ++j) cblas_daxpy(3 - l, -e[j] / e[l + 1], work.data() + l, 1, column(u, l + 1, j), 1);
      }
      for (int i = l + 1; i <= 3; ++i) at(v, i, l) = e[i];
    }
  }
  s[3] = at(u, 3, 3);
  e[2] = at(u, 2, 3);
  e[3] = 0;
  for (int i = 1; i <= 3; ++i) at(u, i, 3) = 0;
  at(u, 3, 3) = 1;
  for (int l = 2; l >= 1; --l) {
    if (s[l] != 0) {
      for (int j = l + 1; j <= 3; ++j) {
        const double t = -cblas_ddot(4 - l, column(u, l, l), 1, column(u, l, j), 1) / at(u, l, l);
        cblas_daxpy(4 - l, t, column(u, l, l), 1, column(u, l, j), 1);
      }
      cblas_dscal(4 - l, -1.0, column(u, l, l), 1);
      at(u, l, l) = 1.0 + at(u, l, l);
      for (int i = 1; i < l; ++i) at(u, i, l) = 0;
    } else {
      for (int i = 1; i <= 3; ++i) at(u, i, l) = 0;
      at(u, l, l) = 1;
    }
  }
  for (int l = 3; l >= 1; --l) {
    if (l == 1 && e[l] != 0) for (int j = l + 1; j <= 3; ++j) {
      const double t = -cblas_ddot(3 - l, column(v, l + 1, l), 1, column(v, l + 1, j), 1) / at(v, l + 1, l);
      cblas_daxpy(3 - l, t, column(v, l + 1, l), 1, column(v, l + 1, j), 1);
    }
    for (int i = 1; i <= 3; ++i) at(v, i, l) = 0;
    at(v, l, l) = 1;
  }
  int remaining = 3, iterations = 0;
  while (remaining != 0) {
    if (iterations >= 30) return remaining;
    int l = remaining - 1;
    for (; l > 0; --l) {
      const double test = std::abs(s[l]) + std::abs(s[l + 1]);
      const double rounded = test + std::abs(e[l]);
      if (!(rounded - test > 1e-15 * test)) { e[l] = 0; break; }
    }
    int mode = 4;
    if (l != remaining - 1) {
      int ls = remaining;
      for (; ls > l; --ls) {
        double test = 0;
        if (ls != remaining) test = test + std::abs(e[ls]);
        if (ls != l + 1) test = test + std::abs(e[ls - 1]);
        const double rounded = test + std::abs(s[ls]);
        if (!(rounded - test > 1e-15 * test)) { s[ls] = 0; break; }
      }
      if (ls == l) mode = 3;
      else if (ls == remaining) mode = 1;
      else { mode = 2; l = ls; }
    }
    ++l;
    double cs, sn;
    if (mode == 1) {
      double f = e[remaining - 1]; e[remaining - 1] = 0;
      for (int k = remaining - 1; k >= l; --k) {
        double t = s[k]; cblas_drotg(&t, &f, &cs, &sn); s[k] = t;
        if (k != l) { f = -sn * e[k - 1]; e[k - 1] = cs * e[k - 1]; }
        cblas_drot(3, column(v, 1, k), 1, column(v, 1, remaining), 1, cs, sn);
      }
    } else if (mode == 2) {
      double f = e[l - 1]; e[l - 1] = 0;
      for (int k = l; k <= remaining; ++k) {
        double t = s[k]; cblas_drotg(&t, &f, &cs, &sn); s[k] = t;
        f = -sn * e[k]; e[k] = cs * e[k];
        cblas_drot(3, column(u, 1, k), 1, column(u, 1, l - 1), 1, cs, sn);
      }
    } else if (mode == 3) {
      const double scale = std::max({std::abs(s[remaining]), std::abs(s[remaining - 1]), std::abs(e[remaining - 1]), std::abs(s[l]), std::abs(e[l])});
      const double sm = s[remaining] / scale, smm1 = s[remaining - 1] / scale, emm1 = e[remaining - 1] / scale;
      const double sl = s[l] / scale, el = e[l] / scale;
      const double b = ((smm1 + sm) * (smm1 - sm) + emm1 * emm1) / 2.0;
      const double c = (sm * emm1) * (sm * emm1);
      double shift = 0;
      if (b != 0 || c != 0) { shift = std::sqrt(b * b + c); if (b < 0) shift = -shift; shift = c / (b + shift); }
      double f = (sl + sm) * (sl - sm) + shift, g = sl * el;
      for (int k = l; k < remaining; ++k) {
        cblas_drotg(&f, &g, &cs, &sn);
        if (k != l) e[k - 1] = f;
        f = cs * s[k] + sn * e[k]; e[k] = cs * e[k] - sn * s[k];
        g = sn * s[k + 1]; s[k + 1] = cs * s[k + 1];
        cblas_drot(3, column(v, 1, k), 1, column(v, 1, k + 1), 1, cs, sn);
        cblas_drotg(&f, &g, &cs, &sn); s[k] = f;
        f = cs * e[k] + sn * s[k + 1]; s[k + 1] = -sn * e[k] + cs * s[k + 1];
        g = sn * e[k + 1]; e[k + 1] = cs * e[k + 1];
        cblas_drot(3, column(u, 1, k), 1, column(u, 1, k + 1), 1, cs, sn);
      }
      e[remaining - 1] = f;
      ++iterations;
    } else {
      if (!(s[l] >= 0)) { s[l] = -s[l]; cblas_dscal(3, -1.0, column(v, 1, l), 1); }
      while (l != 3 && !(s[l] >= s[l + 1])) {
        std::swap(s[l], s[l + 1]);
        cblas_dswap(3, column(v, 1, l), 1, column(v, 1, l + 1), 1);
        cblas_dswap(3, column(u, 1, l), 1, column(u, 1, l + 1), 1);
        ++l;
      }
      iterations = 0;
      --remaining;
    }
  }
  return 0;
}
}  // namespace
int loess_svd_three(const double* matrix, double* singular, double* left, double* right) {
  Small u{}, v{};
  for (int j = 1; j <= 3; ++j) for (int i = 1; i <= 3; ++i)
    at(u, i, j) = matrix[i - 1 + (j - 1) * 3];
  std::array<double, 4> sigma{};
  const int status = svd_three(u, v, sigma);
  for (int j = 1; j <= 3; ++j) {
    singular[j - 1] = sigma[j];
    for (int i = 1; i <= 3; ++i) {
      left[i - 1 + (j - 1) * 3] = at(u, i, j);
      right[i - 1 + (j - 1) * 3] = at(v, i, j);
    }
  }
  return status;
}
void loess_quadratic_local(double q, const std::vector<double>& x, const std::vector<double>& y,
    int nf, double span, std::vector<int>& psi, double& rcond, int& singular, double* coefficients) {
  const int n = static_cast<int>(x.size());
  std::vector<double> distance(n), weight(nf), response(nf), design(static_cast<size_t>(nf) * 3);
  for (int i = 0; i < n; ++i) distance[i] = 0 + (x[i] - q) * (x[i] - q);
  select_neighbors(n, nf, distance, psi);
  const double radius = distance[psi[nf - 1] - 1] * std::max(1.0, span);
  if (radius <= 0) log_warn("Seurat-order LOESS numerical warning 120");
  for (int i = 0; i < nf; ++i) weight[i] = std::sqrt(distance[psi[i] - 1] / radius);
  for (double& value : weight) { const double remaining = 1 - value * value * value; value = std::sqrt((remaining * remaining) * remaining); }
  if (std::abs(weight[cblas_idamax(nf, weight.data(), 1)]) == 0) {
    log_warn("Seurat-order LOESS local pseudoinverse diagnostic"); log_warn("Seurat-order LOESS local pseudoinverse diagnostic"); log_warn("Seurat-order LOESS numerical warning 121");
  }
  for (int i = 0; i < nf; ++i) {
    design[i] = weight[i];
    design[i + nf] = weight[i] * (x[psi[i] - 1] - q);
    const double offset = x[psi[i] - 1] - q;
    design[i + 2 * nf] = weight[i] * (offset * offset);
    response[i] = weight[i] * y[psi[i] - 1];
  }
  std::array<double, 3> column_norm{}, auxiliary{};
  for (int j = 0; j < 3; ++j) {
    double norm = 0;
    for (int i = 0; i < nf; ++i) norm = norm + design[i + j * nf] * design[i + j * nf];
    norm = std::sqrt(norm);
    if (0 < norm) { for (int i = 0; i < nf; ++i) design[i + j * nf] /= norm; column_norm[j] = norm; }
    else column_norm[j] = 1;
  }
  qr_three(design, nf, auxiliary);
  apply_qt(design, nf, auxiliary, response);
  Small u{}, v{};
  for (int i = 1; i <= 3; ++i) for (int j = i; j <= 3; ++j) at(u, i, j) = design[i - 1 + (j - 1) * nf];
  std::array<double, 4> sigma{};
  if (svd_three(u, v, sigma) != 0) log_warn("Seurat-order LOESS numerical warning 182");
  const double tolerance = sigma[1] * (100 * std::numeric_limits<double>::epsilon());
  rcond = std::min(rcond, sigma[3] / sigma[1]);
  if (sigma[3] <= tolerance) {
    ++singular;
    if (singular == 1) for (int i = 0; i < 3; ++i) log_warn("Seurat-order LOESS local pseudoinverse diagnostic");
    else if (singular == 2) log_warn("Seurat-order LOESS local pseudoinverse diagnostic");
  }
  for (int j = 1; j <= 3; ++j) for (int i = 1; i <= 3; ++i) at(v, j, i) /= column_norm[j - 1];
  std::array<double, 3> gamma{};
  for (int j = 1; j <= 3; ++j) gamma[j - 1] = tolerance < sigma[j] ? cblas_ddot(3, column(u, 1, j), 1, response.data(), 1) / sigma[j] : 0;
  for (int j = 0; j <= 1; ++j) coefficients[j] = cblas_ddot(3, column(v, j + 1, 1), pitch, gamma.data(), 1);
}
}  // namespace msa
