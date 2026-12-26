// scikit-learn's BayesianGaussianMixture started by KMeans, for one feature. See
// msa/sklearn_mixture.hpp.
//
// Written from the public source of scikit-learn 1.9.1 (BSD-3-Clause; Copyright (c) 2007-2026
// The scikit-learn developers): sklearn/mixture/_base.py (BaseMixture.fit_predict,
// _initialize_parameters, _estimate_log_prob_resp), sklearn/mixture/_bayesian_mixture.py,
// sklearn/mixture/_gaussian_mixture.py (_estimate_gaussian_parameters,
// _estimate_gaussian_covariances_full, _compute_precision_cholesky,
// _estimate_log_gaussian_prob), sklearn/cluster/_kmeans.py (KMeans.fit, _kmeans_plusplus,
// _kmeans_single_lloyd, _tolerance), sklearn/cluster/_k_means_lloyd.pyx, _k_means_common.pyx,
// sklearn/metrics/pairwise.py (_euclidean_distances) and sklearn/utils/_array_api.py
// (_logsumexp). The order in which numpy adds (its pairwise sum; in sequence along the first axis)
// and the draws of numpy's legacy generator (choice with probabilities, uniform) were taken from
// numpy's documentation and public source (BSD-3-Clause) and checked through its interface. The
// digamma function is the textbook recurrence and asymptotic series (Abramowitz and Stegun 6.3.5
// and 6.3.18); scipy's own routine was not read. Every expression is evaluated in the order of the
// Python source; this file is compiled without fused multiply-add.
#include "msa/sklearn_mixture.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "msa/common.hpp"

namespace msa {
namespace sklearn {

double numpy_pairwise_sum(const double* a, int64_t n) {
  if (n < 8) {
    double s = 0.0;
    for (int64_t i = 0; i < n; ++i) s += a[i];
    return s;
  }
  if (n <= 128) {
    double r[8];
    for (int j = 0; j < 8; ++j) r[j] = a[j];
    int64_t i = 8;
    for (; i < n - (n % 8); i += 8)
      for (int j = 0; j < 8; ++j) r[j] += a[i + j];
    double res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
    for (; i < n; ++i) res += a[i];
    return res;
  }
  int64_t n2 = n / 2;
  n2 -= n2 % 8;
  return numpy_pairwise_sum(a, n2) + numpy_pairwise_sum(a + n2, n - n2);
}

double digamma(double x) {
  if (!(x > 0.0)) fail("digamma: the argument must be positive");
  double shift = 0.0;
  while (x < 10.0) {
    shift += 1.0 / x;
    x += 1.0;
  }
  const double z = 1.0 / (x * x);
  // sum of B_2k / (2k x^2k), k = 1 .. 7
  const double series =
      z * (1.0 / 12.0 - z * (1.0 / 120.0 - z * (1.0 / 252.0 - z * (1.0 / 240.0 - z * (1.0 / 132.0 - z * (691.0 / 32760.0 - z / 12.0))))));
  return std::log(x) - 0.5 / x - series - shift;
}

namespace {

// _euclidean_distances(centre, X, Y_norm_squared, squared=True) for one feature: -2 (c x) + c^2,
// then + x^2, negative values set to 0.
inline double squared_distance(double c, double c2, double x, double x2) {
  double d = -2.0 * (c * x);
  d += c2;
  d += x2;
  return d < 0.0 ? 0.0 : d;
}

// One Lloyd iteration for one feature (lloyd_iter_chunked_dense with one thread): the label of a
// sample is the first centre with the smallest c^2 - 2 x c; the new centres are the sums of
// their samples, in the order of the samples, times 1 / count.
void lloyd_iteration(const std::vector<double>& x, const std::vector<double>& centers_old, std::vector<double>& centers_new,
                     std::vector<int32_t>& labels, std::vector<double>& center_shift, bool update_centers) {
  const int k = static_cast<int>(centers_old.size());
  std::vector<double> c2(k), weight(k, 0.0), sums(k, 0.0);
  for (int j = 0; j < k; ++j) c2[j] = centers_old[j] * centers_old[j];
  for (size_t i = 0; i < x.size(); ++i) {
    double best = c2[0] + -2.0 * (x[i] * centers_old[0]);
    int label = 0;
    for (int j = 1; j < k; ++j) {
      const double d = c2[j] + -2.0 * (x[i] * centers_old[j]);
      if (d < best) {
        best = d;
        label = j;
      }
    }
    labels[i] = label;
    if (update_centers) {
      weight[label] += 1.0;
      sums[label] += x[i] * 1.0;
    }
  }
  if (!update_centers) return;
  for (int j = 0; j < k; ++j)
    if (weight[j] == 0.0)
      fail("k-means: a cluster is left without samples (scikit-learn's relocation of an empty cluster is not written)");
  for (int j = 0; j < k; ++j) {
    const double alpha = 1.0 / weight[j];
    centers_new[j] = sums[j] * alpha;
    const double d = centers_new[j] - centers_old[j];
    center_shift[j] = std::sqrt(d * d);
  }
}

}  // namespace

KMeans kmeans_1d(const std::vector<double>& data, NumpyRandomState& rs, const KMeansOptions& options) {
  const int64_t n = static_cast<int64_t>(data.size());
  const int k = options.n_clusters;
  if (k < 1 || n < k) fail("k-means: fewer samples than clusters");
  // _tolerance: tol x the variance of the data (numpy.var: pairwise sums)
  const double mean0 = numpy_pairwise_sum(data.data(), n) / static_cast<double>(n);
  std::vector<double> x(n);
  for (int64_t i = 0; i < n; ++i) {
    const double d = data[i] - mean0;
    x[i] = d * d;
  }
  const double tol = numpy_pairwise_sum(x.data(), n) / static_cast<double>(n) * options.tol;
  // the data centred on their mean (X -= X.mean(axis=0)); squared norms
  const double x_mean = mean0;
  std::vector<double> x2(n);
  for (int64_t i = 0; i < n; ++i) {
    x[i] = data[i] - x_mean;
    x2[i] = x[i] * x[i];
  }

  // ---- k-means++ ----
  std::vector<double> centers(k);
  std::vector<double> closest(n);
  {
    // choice(n, p = 1/n each): cdf = cumsum(p) / cdf[-1]; the number of entries <= one random_sample()
    const double p = 1.0 / static_cast<double>(n);
    std::vector<double> cdf(n);
    double acc = 0.0;
    for (int64_t i = 0; i < n; ++i) {
      acc += p;
      cdf[i] = acc;
    }
    const double last = cdf[n - 1];
    for (double& v : cdf) v /= last;
    const double u = rs.random_sample();
    const int64_t id = std::upper_bound(cdf.begin(), cdf.end(), u) - cdf.begin();
    centers[0] = x[std::min(id, n - 1)];
  }
  double current_pot = 0.0;
  {
    const double c2 = centers[0] * centers[0];
    for (int64_t i = 0; i < n; ++i) {
      closest[i] = squared_distance(centers[0], c2, x[i], x2[i]);
      current_pot += closest[i];
    }
  }
  const int n_local_trials = 2 + static_cast<int>(std::log(static_cast<double>(k)));
  std::vector<double> cumulative(n), candidate_distance(n), best_distance(n);
  for (int c = 1; c < k; ++c) {
    std::vector<double> rand_vals(n_local_trials);
    for (double& v : rand_vals) v = rs.uniform(0.0, 1.0) * current_pot;
    double acc = 0.0;
    for (int64_t i = 0; i < n; ++i) {
      acc += 1.0 * closest[i];
      cumulative[i] = acc;
    }
    double best_pot = 0.0;
    int64_t best_id = -1;
    for (int t = 0; t < n_local_trials; ++t) {
      int64_t id = std::lower_bound(cumulative.begin(), cumulative.end(), rand_vals[t]) - cumulative.begin();
      if (id > n - 1) id = n - 1;
      const double cand = x[id], cand2 = x[id] * x[id];
      double pot = 0.0;
      for (int64_t i = 0; i < n; ++i) {
        const double d = squared_distance(cand, cand2, x[i], x2[i]);
        candidate_distance[i] = std::min(closest[i], d);
        pot += candidate_distance[i];
      }
      if (best_id < 0 || pot < best_pot) {  // numpy.argmin: the first of equal potentials
        best_pot = pot;
        best_id = id;
        best_distance = candidate_distance;
      }
    }
    current_pot = best_pot;
    closest = best_distance;
    centers[c] = x[best_id];
  }

  // ---- Lloyd ----
  KMeans r;
  r.labels.assign(n, -1);
  std::vector<int32_t> labels_old(n, -1);
  std::vector<double> centers_new(k, 0.0), shift(k, 0.0);
  int iterations = 0;
  for (int it = 0; it < options.max_iter; ++it) {
    iterations = it + 1;
    lloyd_iteration(x, centers, centers_new, r.labels, shift, true);
    std::swap(centers, centers_new);
    if (r.labels == labels_old) {
      r.strict_convergence = true;
      break;
    }
    double total = 0.0;
    for (int j = 0; j < k; ++j) total += shift[j] * shift[j];
    if (total <= tol) break;
    labels_old = r.labels;
  }
  if (!r.strict_convergence) lloyd_iteration(x, centers, centers, r.labels, shift, false);
  r.n_iter = iterations;
  double inertia = 0.0;
  for (int64_t i = 0; i < n; ++i) {
    const double d = x[i] - centers[r.labels[i]];
    inertia += d * d;
  }
  r.inertia = inertia;
  r.centers.resize(k);
  for (int j = 0; j < k; ++j) r.centers[j] = centers[j] + x_mean;
  return r;
}

namespace {

struct Fit {
  const std::vector<double>& x;
  const MixtureOptions& o;
  double mean_prior, covariance_prior, weight_prior;
  MixtureParameters p;
  int n() const { return static_cast<int>(x.size()); }

  // _estimate_gaussian_parameters and the three _estimate_* updates, from responsibilities
  // (row-major n x K).
  void m_step(const std::vector<double>& resp) {
    const int K = o.n_components;
    const int64_t N = static_cast<int64_t>(x.size());
    const double eps = std::numeric_limits<double>::epsilon();
    std::vector<double> nk(K, 0.0), xk(K, 0.0), sk(K, 0.0);
    for (int64_t i = 0; i < N; ++i)
      for (int k = 0; k < K; ++k) nk[k] += resp[i * K + k];
    for (int k = 0; k < K; ++k) nk[k] += 10 * eps;
    for (int k = 0; k < K; ++k) {
      double s = 0.0;
      for (int64_t i = 0; i < N; ++i) s += resp[i * K + k] * x[i];
      xk[k] = s / nk[k];
    }
    for (int k = 0; k < K; ++k) {
      double s = 0.0;
      for (int64_t i = 0; i < N; ++i) {
        const double diff = x[i] - xk[k];
        s += (resp[i * K + k] * diff) * diff;
      }
      sk[k] = s / nk[k];
      sk[k] += o.reg_covar;
    }
    // _estimate_weights (dirichlet_process): (1 + nk, prior + the sum of the later components' nk)
    p.weight_a.assign(K, 0.0);
    p.weight_b.assign(K, 0.0);
    {
      std::vector<double> tail(K, 0.0);  // cumsum of nk reversed
      double acc = 0.0;
      for (int j = 0; j < K; ++j) {
        acc += nk[K - 1 - j];
        tail[j] = acc;
      }
      for (int k = 0; k < K; ++k) {
        p.weight_a[k] = 1.0 + nk[k];
        p.weight_b[k] = weight_prior + (k < K - 1 ? tail[K - 2 - k] : 0.0);
      }
    }
    // _estimate_means
    p.mean_precision.assign(K, 0.0);
    p.means.assign(K, 0.0);
    for (int k = 0; k < K; ++k) {
      p.mean_precision[k] = 1.0 + nk[k];
      p.means[k] = (1.0 * mean_prior + nk[k] * xk[k]) / p.mean_precision[k];
    }
    // _estimate_wishart_full, then the Cholesky factor of the precision
    p.degrees_of_freedom.assign(K, 0.0);
    p.covariances.assign(K, 0.0);
    p.precisions_cholesky.assign(K, 0.0);
    for (int k = 0; k < K; ++k) {
      p.degrees_of_freedom[k] = 1.0 + nk[k];
      const double diff = xk[k] - mean_prior;
      double c = covariance_prior + nk[k] * sk[k] + nk[k] * 1.0 / p.mean_precision[k] * (diff * diff);
      c /= p.degrees_of_freedom[k];
      p.covariances[k] = c;
      if (!(c > 0.0)) fail("mixture: a component has an ill-defined covariance");
      p.precisions_cholesky[k] = 1.0 / std::sqrt(c);
    }
  }

  // _estimate_weighted_log_prob for the values `v`: row-major |v| x K.
  std::vector<double> weighted_log_prob(const MixtureParameters& q, const std::vector<double>& v) const {
    const int K = o.n_components;
    static const double log_2pi = std::log(2 * M_PI);
    std::vector<double> per_component(K), log_det(K), log_weight(K);
    {
      std::vector<double> dsum(K), da(K), db(K);
      for (int k = 0; k < K; ++k) {
        dsum[k] = digamma(q.weight_a[k] + q.weight_b[k]);
        da[k] = digamma(q.weight_a[k]);
        db[k] = digamma(q.weight_b[k]);
      }
      double acc = 0.0;
      for (int k = 0; k < K; ++k) {
        log_weight[k] = da[k] - dsum[k] + (k == 0 ? 0.0 : acc);
        acc += db[k] - dsum[k];
      }
    }
    for (int k = 0; k < K; ++k) {
      log_det[k] = std::log(q.precisions_cholesky[k]);
      const double log_lambda = 1 * std::log(2.0) + digamma(0.5 * (q.degrees_of_freedom[k] - 0));
      per_component[k] = 0.5 * (log_lambda - 1 / q.mean_precision[k]);
    }
    std::vector<double> out(v.size() * K);
    for (size_t i = 0; i < v.size(); ++i)
      for (int k = 0; k < K; ++k) {
        const double y = v[i] * q.precisions_cholesky[k] - q.means[k] * q.precisions_cholesky[k];
        const double log_prob = y * y;
        const double log_gauss = (-0.5 * (1 * log_2pi + log_prob) + log_det[k]) - 0.5 * 1 * std::log(q.degrees_of_freedom[k]);
        out[i * K + k] = (log_gauss + per_component[k]) + log_weight[k];
      }
    return out;
  }

  // _estimate_log_prob_resp: log_prob_norm per value and log responsibilities.
  void log_resp(const MixtureParameters& q, const std::vector<double>& v, std::vector<double>& norm, std::vector<double>& lr) const {
    const int K = o.n_components;
    lr = weighted_log_prob(q, v);
    norm.assign(v.size(), 0.0);
    for (size_t i = 0; i < v.size(); ++i) {
      double* row = lr.data() + i * K;
      // _logsumexp: the largest entries are taken out and counted; log1p of the rest over the count
      double amax = row[0];
      for (int k = 1; k < K; ++k) amax = std::max(amax, row[k]);
      double m = 0.0, s = 0.0;
      const double shift = std::isfinite(amax) ? amax : 0.0;
      for (int k = 0; k < K; ++k) {
        if (row[k] == amax) {
          m += 1.0;
          s += 0.0;
        } else {
          s += std::exp(row[k] - shift);
        }
      }
      if (s != 0.0) s = s / m;
      norm[i] = std::log1p(s) + std::log(m) + amax;
      for (int k = 0; k < K; ++k) row[k] = row[k] - norm[i];
    }
  }

  double lower_bound(const std::vector<double>& lr) const {
    const int K = o.n_components;
    std::vector<double> terms(lr.size());
    for (size_t i = 0; i < lr.size(); ++i) terms[i] = std::exp(lr[i]) * lr[i];
    const double entropy = numpy_pairwise_sum(terms.data(), static_cast<int64_t>(terms.size()));
    double log_wishart = 0.0, beta = 0.0, log_mp = 0.0;
    for (int k = 0; k < K; ++k) {
      const double dof = p.degrees_of_freedom[k];
      const double log_det = std::log(p.precisions_cholesky[k]) - 0.5 * 1 * std::log(dof);
      log_wishart += -(dof * log_det + dof * 1 * 0.5 * std::log(2.0) + std::lgamma(0.5 * (dof - 0)));
      beta += std::lgamma(p.weight_a[k]) + std::lgamma(p.weight_b[k]) - std::lgamma(p.weight_a[k] + p.weight_b[k]);
      log_mp += std::log(p.mean_precision[k]);
    }
    const double log_norm_weight = -beta;
    return -entropy - log_wishart - log_norm_weight - 0.5 * 1 * log_mp;
  }
};

}  // namespace

BayesianMixture bayesian_gaussian_mixture_1d(const std::vector<double>& x, const MixtureOptions& options) {
  const int64_t n = static_cast<int64_t>(x.size());
  const int K = options.n_components;
  if (n < 2 || n < K) fail("mixture: fewer samples than components");
  BayesianMixture r;
  // _check_parameters: the priors from the data
  r.weight_concentration_prior = 1.0 / K;
  r.mean_prior = numpy_pairwise_sum(x.data(), n) / static_cast<double>(n);
  {
    // numpy.cov: the sum of squared deviations from the mean, times 1 / (n - 1)
    double s = 0.0;
    for (int64_t i = 0; i < n; ++i) {
      const double d = x[i] - r.mean_prior;
      s += d * d;
    }
    r.covariance_prior = s * (1.0 / static_cast<double>(n - 1));
  }
  NumpyRandomState rs(options.random_state);
  Fit fit{x, options, r.mean_prior, r.covariance_prior, r.weight_concentration_prior, MixtureParameters()};
  double best = -std::numeric_limits<double>::infinity();
  std::vector<double> resp(n * K), norm, lr;
  for (int init = 0; init < options.n_init; ++init) {
    MixtureStart s;
    KMeansOptions ko;
    ko.n_clusters = K;
    s.kmeans = kmeans_1d(x, rs, ko);
    std::fill(resp.begin(), resp.end(), 0.0);
    for (int64_t i = 0; i < n; ++i) resp[i * K + s.kmeans.labels[i]] = 1.0;
    fit.m_step(resp);
    double lower = -std::numeric_limits<double>::infinity();
    for (int it = 1; it <= options.max_iter; ++it) {
      const double prev = lower;
      fit.log_resp(fit.p, x, norm, lr);
      for (size_t i = 0; i < lr.size(); ++i) resp[i] = std::exp(lr[i]);
      fit.m_step(resp);
      lower = fit.lower_bound(lr);
      s.lower_bound.push_back(lower);
      s.n_iter = it;
      if (std::fabs(lower - prev) < options.tol) {
        s.converged = true;
        break;
      }
    }
    s.parameters = fit.p;
    if (lower > best || best == -std::numeric_limits<double>::infinity()) {
      best = lower;
      r.kept_start = init;
      r.parameters = fit.p;
      r.n_iter = s.n_iter;
      r.converged = s.converged;
    }
    r.starts.push_back(std::move(s));
  }
  r.lower_bound = best;
  // weights_ (_set_parameters, dirichlet_process)
  {
    const MixtureParameters& q = r.parameters;
    r.weights.assign(K, 0.0);
    double prod = 1.0, total = 0.0;
    for (int k = 0; k < K; ++k) {
      const double sum = q.weight_a[k] + q.weight_b[k];
      r.weights[k] = q.weight_a[k] / sum * prod;
      prod *= q.weight_b[k] / sum;
    }
    total = numpy_pairwise_sum(r.weights.data(), K);
    for (double& w : r.weights) w /= total;
  }
  return r;
}

std::vector<double> BayesianMixture::predict_proba(const std::vector<double>& v) const {
  MixtureOptions o;
  o.n_components = static_cast<int>(parameters.means.size());
  const std::vector<double> none;
  Fit fit{none, o, mean_prior, covariance_prior, weight_concentration_prior, parameters};
  std::vector<double> norm, lr;
  fit.log_resp(parameters, v, norm, lr);
  for (double& value : lr) value = std::exp(value);
  return lr;
}

int BayesianMixture::component_of_largest_mean() const {
  int best = 0;
  for (size_t k = 1; k < parameters.means.size(); ++k)
    if (parameters.means[k] > parameters.means[best]) best = static_cast<int>(k);
  return best;
}

}  // namespace sklearn
}  // namespace msa
