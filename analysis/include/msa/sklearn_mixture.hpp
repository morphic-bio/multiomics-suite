// scikit-learn's BayesianGaussianMixture and the KMeans that starts it, for data of ONE feature,
// as SnapATAC2's doublet step calls them:
//   BayesianGaussianMixture(n_components=2, n_init=10, max_iter=1000, random_state=seed).fit(X)
// with every other argument at its default (covariance_type="full", tol=1e-3, reg_covar=1e-6,
// init_params="kmeans", weight_concentration_prior_type="dirichlet_process", the priors None).
//
// Written from the public source of scikit-learn 1.9.1 (BSD-3-Clause): sklearn/mixture/_base.py,
// _bayesian_mixture.py, _gaussian_mixture.py, sklearn/cluster/_kmeans.py, _k_means_lloyd.pyx,
// _k_means_common.pyx, sklearn/metrics/pairwise.py (the squared distances of k-means++) and
// sklearn/utils/_array_api.py (_logsumexp); the draws are numpy's legacy generator
// (msa/numpy_random.hpp), in the order scikit-learn makes them. Checked start by start against
// scikit-learn (validation/snapatac2_compat/export_doublet_steps.py, tests/unit/
// test_snapatac2_doublets.cpp).
//
// What is the same as scikit-learn's and what is not: the draws, the k-means labels of every
// start, the number of iterations of every start and the start that is kept are scikit-learn's;
// the fitted parameters and the probabilities agree with it to rounding and not bit for bit,
// because scikit-learn takes three sums of every iteration from the BLAS (the weighted mean and
// the weighted variance of a component, and the prior variance), whose order of addition depends
// on the BLAS kernel, where this code adds in the order of the samples. Sums that numpy makes
// itself are made in numpy's order (pairwise for a contiguous run, in sequence along the first
// axis of a two-dimensional array).
#pragma once

#include <cstdint>
#include <vector>

#include "msa/numpy_random.hpp"

namespace msa {
namespace sklearn {

// numpy's sum of a contiguous run of doubles: in sequence under 8 values, eight partial sums up
// to 128, halves (the first a multiple of 8) above.
double numpy_pairwise_sum(const double* a, int64_t n);

// The digamma function for x > 0 (recurrence up to x >= 10, then the asymptotic series).
double digamma(double x);

struct KMeansOptions {
  int n_clusters = 2;
  int max_iter = 300;
  double tol = 1e-4;
};
struct KMeans {
  std::vector<int32_t> labels;
  std::vector<double> centers;  // with the mean of the data added back, as cluster_centers_
  int n_iter = 0;
  bool strict_convergence = false;
  double inertia = 0.0;
};
// KMeans(n_clusters, n_init=1, random_state=rs).fit(x).labels_ for x of shape (n, 1): the data
// centred on their mean, one k-means++ start (the first centre by choice(n, p=uniform), each
// further one the better of 2 + int(ln k) candidates drawn in proportion to the squared distance
// to the nearest centre), Lloyd iterations until the labels repeat or the squared shift of the
// centres is at most tol x the variance of the data. A start that leaves a cluster without
// samples is an error here (scikit-learn moves a centre to the farthest sample, chosen through
// numpy.argpartition; with two clusters on one feature it cannot happen).
KMeans kmeans_1d(const std::vector<double>& x, NumpyRandomState& random_state, const KMeansOptions& options = KMeansOptions());

struct MixtureOptions {
  int n_components = 2;
  int n_init = 10;
  int max_iter = 1000;
  double tol = 1e-3;
  double reg_covar = 1e-6;
  uint32_t random_state = 0;
};
// The parameters scikit-learn keeps for a start (BayesianGaussianMixture._get_parameters).
struct MixtureParameters {
  std::vector<double> weight_a, weight_b;   // weight_concentration_ (the two Beta parameters per component)
  std::vector<double> mean_precision;       // mean_precision_
  std::vector<double> means;                // means_
  std::vector<double> degrees_of_freedom;   // degrees_of_freedom_
  std::vector<double> covariances;          // covariances_
  std::vector<double> precisions_cholesky;  // precisions_cholesky_
};
struct MixtureStart {
  KMeans kmeans;
  int n_iter = 0;
  bool converged = false;
  std::vector<double> lower_bound;  // after every iteration
  MixtureParameters parameters;     // at the end of the start
};
struct BayesianMixture {
  double mean_prior = 0.0, covariance_prior = 0.0, weight_concentration_prior = 0.0;
  std::vector<MixtureStart> starts;
  int kept_start = 0;               // the first start with the largest final lower bound
  MixtureParameters parameters;     // of the kept start
  double lower_bound = 0.0;
  int n_iter = 0;
  bool converged = false;
  std::vector<double> weights;      // weights_
  // predict_proba(x): one row per value, n_components columns, row-major.
  std::vector<double> predict_proba(const std::vector<double>& x) const;
  // numpy.argmax(means_): the component with the largest mean, the first of equal ones.
  int component_of_largest_mean() const;
};
BayesianMixture bayesian_gaussian_mixture_1d(const std::vector<double>& x, const MixtureOptions& options = MixtureOptions());

}  // namespace sklearn
}  // namespace msa
