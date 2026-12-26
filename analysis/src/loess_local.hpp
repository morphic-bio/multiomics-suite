#pragma once
#include <vector>
namespace msa {
// Column-major 3x3 SVD used by the local fit; exposed here for the frozen
// negligible-element boundary controls. Singular vectors are column-major.
int loess_svd_three(const double* matrix, double* singular, double* left, double* right);
// One-dimensional quadratic local fit. The fixed input order is carried by psi
// across knots, including equal predictor values.
void loess_quadratic_local(double q, const std::vector<double>& x, const std::vector<double>& y,
    int neighbors, double span, std::vector<int>& psi, double& rcond, int& singular, double* coefficients);
}
