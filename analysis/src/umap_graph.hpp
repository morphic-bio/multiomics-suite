// Narrow fuzzy graph and curve fit adapted from umappp 3.3.2.
// Copyright (c) 2022 Aaron Lun. BSD-2-Clause; original notice retained in
// analysis/licenses/umappp-BSD-2-Clause.txt. Author approved permissive source
// inspection for dependency removal. Modified: concrete suite neighbour
// storage and worker dispatch; algorithm and arithmetic order retained.
#pragma once
#include "msa/parallel.hpp"
#include "umap_layout.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>
namespace msa::layout {
struct SimilarityOptions {
  double local_connectivity = 1;
  double bandwidth = 1;
  double min_k_dist_scale = 1e-3;
  int num_threads = 1;
};
inline void similarities(Neighbors& x, const SimilarityOptions& options) {

    const int raw_connect_index = static_cast<int>(options.local_connectivity);
    const double interpolation = options.local_connectivity - raw_connect_index;

    const int npoints = x.size();
    workers::parallelize(options.num_threads, npoints, [&](const int, const int start, const int length) -> void {
        std::vector<double> active_delta;

        for (int i = start, end = start + length; i < end; ++i) {
            auto& all_neighbors = x[i];
            const int num_neighbors = all_neighbors.size();
            if (num_neighbors == 0) {
                continue;
            }

            int num_zero = 0;
            for (const auto& f : all_neighbors) {
                if (f.second) {
                    break;
                }
                ++num_zero;
            }

            if ((num_neighbors - num_zero <= raw_connect_index)) {

                for (int k = 0; k < num_neighbors; ++k) {
                    all_neighbors[k].second = 1;
                }
                continue;
            }
            const int connect_index = num_zero + raw_connect_index;
            const double lower = (connect_index > 0 ? all_neighbors[connect_index - 1].second : static_cast<double>(0));
            const double upper = all_neighbors[connect_index].second;
            const double rho = lower + interpolation * (upper - lower);

            active_delta.clear();
            double num_le_rho = num_zero;
            for (int k = num_zero; k < num_neighbors; ++k) {
                const auto curdist = all_neighbors[k].second;
                if (curdist > rho) {
                    active_delta.push_back(curdist - rho);
                } else {
                    ++num_le_rho;
                }
            }

            if (active_delta.empty()) {

                for (int k = 0; k < num_neighbors; ++k) {
                    all_neighbors[k].second = 1;
                }
                continue;
            }

            double sigma = active_delta.back();

            double lo = 0.0;
            constexpr double max_val = std::numeric_limits<double>::max();
            double hi = max_val;

            const double target = std::log2(num_neighbors + 1) * options.bandwidth;

            constexpr int max_iter = 64;
            for (int iter = 0; iter < max_iter; ++iter) {
                double observed = num_le_rho;
                double deriv = 0;

                const double invsigma = 1 / sigma, invsigma2 = invsigma * invsigma;
                for (const auto d : active_delta) {
                    const double current = std::exp(- d * invsigma);
                    observed += current;
                    deriv += d * current * invsigma2;
                }

                const double diff = observed - target;
                constexpr double tol = 1e-5;
                if (std::abs(diff) < tol) {
                    break;
                }

                if (diff > 0) {
                    hi = sigma;
                } else {
                    lo = sigma;
                }

                bool nr_ok = false;
                if (true) {

                    if (deriv) {
                        const double alt_sigma = sigma - (diff / deriv);
                        if (alt_sigma > lo && alt_sigma < hi) {
                            sigma = alt_sigma;
                            nr_ok = true;
                        }
                    }
                }

                if (!nr_ok) {

                    if (diff > 0) {
                        sigma += (lo - sigma) / 2;
                    } else {
                        if (hi == max_val) {
                            sigma *= 2;
                        } else {
                            sigma += (hi - sigma) / 2;
                        }
                    }
                }
            }

            double mean_dist = 0;
            for (const auto& x : all_neighbors) {
                mean_dist += x.second;
            }
            mean_dist /= num_neighbors;
            sigma = std::max(options.min_k_dist_scale * mean_dist, sigma);

            const double invsigma = 1 / sigma;
            for (int k = 0; k < num_neighbors; ++k) {
                double& dist = all_neighbors[k].second;
                if (dist > rho) {
                    dist = std::exp(-(dist - rho) * invsigma);
                } else {
                    dist = 1;
                }
            }
        }
    });

    return;
}
inline void combine(Neighbors& x, const double mix_ratio) {
    const int num_obs = x.size();
    auto last = std::vector<int>(num_obs);
    auto original = std::vector<int>(num_obs);

    for (int i = 0; i < num_obs; ++i) {
        auto& current = x[i];
        std::sort(current.begin(), current.end());
        original[i] = x[i].size();
    }

    for (int i = 0; i < num_obs; ++i) {
        auto& current = x[i];

        for (auto& y : current) {
            auto& target = x[y.first];
            auto& curlast = last[y.first];
            const auto& limits = original[y.first];
            while (curlast < limits && target[curlast].first < i) {
                ++curlast;
            }

            if (curlast < limits && target[curlast].first == i) {

                if (i < y.first) {
                    const double product = y.second * target[curlast].second;
                    double prob_final;

                    if (mix_ratio == 1) {
                        prob_final = y.second + target[curlast].second - product;
                    } else if (mix_ratio == 0) {
                        prob_final = product;
                    } else {
                        prob_final = mix_ratio * (y.second + target[curlast].second - product) + (1 - mix_ratio) * product;
                    }

                    y.second = prob_final;
                    target[curlast].second = prob_final;
                }
            } else {
                if (mix_ratio == 1) {
                    target.emplace_back(i, y.second);
                } else if (mix_ratio == 0) {
                    y.second = 0;
                } else {
                    y.second *= mix_ratio;
                    target.emplace_back(i, y.second);
                }
            }
        }
    }

    if (mix_ratio == 0) {
        for (int i = 0; i < num_obs; ++i) {
            auto& current = x[i];
            auto current_size = current.size();
            std::size_t counter = 0;
            for (std::size_t j = 0; j < current_size; ++j) {
                if (current[j].second != 0) {
                    if (counter != j) {
                        current[counter] = current[j];
                    }
                    ++counter;
                }
            }
            current.resize(counter);
        }
    }

    for (auto& current : x) {
        std::sort(current.begin(), current.end());
    }

    return;
}
inline std::pair<double, double> curve_parameters(const double spread, const double min_dist) {
    constexpr std::size_t grid = 300;
    auto grid_x = std::vector<double>(grid);
    auto grid_y = std::vector<double>(grid);
    auto log_x = std::vector<double>(grid);

    const double delta = spread * 3 / grid;
    for (std::size_t g = 0; g < grid; ++g) {
        grid_x[g] = (g + 1) * delta;
        log_x[g] = std::log(grid_x[g]);
        grid_y[g] = (grid_x[g] <= min_dist ? 1 : std::exp(- (grid_x[g] - min_dist) / spread));
    }

    constexpr double limit = 0.5;
    const double x_half = std::log(limit) * -spread + min_dist;
    const double d_half = limit / -spread;
    double b = - d_half * x_half / (1 / limit - 1) / (2 * limit * limit);
    double a = (1 / limit - 1) / std::pow(x_half, 2 * b);

    auto fit_y = std::vector<double>(grid);
    auto xpow = std::vector<double>(grid);
    auto grid_resid = std::vector<double>(grid);

    auto compute_ss = [&](const double A, const double B) -> double {
        double ss = 0;
        for (std::size_t g = 0; g < grid; ++g) {
            xpow[g] = std::pow(grid_x[g], 2 * B);
            fit_y[g] = 1 / (1 + A * xpow[g]);
            grid_resid[g] = grid_y[g] - fit_y[g];
            ss += grid_resid[g] * grid_resid[g];
        }
        return ss;
    };
    double ss = compute_ss(a, b);

    double lm_dampener = 0;

    constexpr int gn_iter = 50;
    for (int it = 0; it < gn_iter; ++it) {

        double da2 = 0, db2 = 0, dadb = 0, da_resid = 0, db_resid = 0;

        for (std::size_t g = 0; g < grid; ++g) {
            const double x2b = xpow[g];
            const double oy = fit_y[g];
            const double resid = grid_resid[g];

            const double da = x2b * oy * oy;

            const double db = a * (log_x[g] * 2) * da;

            da2 += da * da;
            db2 += db * db;
            dadb += da * db;
            da_resid += da * resid;
            db_resid += db * resid;
        }

        bool okay = false;
        double candidate_a, candidate_b, ss_next;

        constexpr double max_dampener = 1024;

        while (lm_dampener < max_dampener) {
            const double mult = 1 + lm_dampener;
            const double damped_da2 = da2 * mult;
            const double damped_db2 = db2 * mult;

            const double determinant = damped_da2 * damped_db2 - dadb * dadb;
            const double delta_a = - (da_resid * damped_db2 - dadb * db_resid) / determinant;
            const double delta_b = - (- da_resid * dadb + damped_da2 * db_resid) / determinant;

            candidate_a = a + delta_a;
            candidate_b = b + delta_b;

            ss_next = compute_ss(candidate_a, candidate_b);
            if (ss_next < ss) {
                okay = true;
                lm_dampener /= 2;
                break;
            }

            if (lm_dampener == 0) {
                lm_dampener = std::numeric_limits<double>::epsilon();
            } else {
                lm_dampener *= 2;
            }
        }

        if (!okay) {
            break;
        }

        constexpr double tol = 1e-6;
        if (ss - ss_next <= ss * tol) {
            break;
        }

        a = candidate_a;
        b = candidate_b;
        ss = ss_next;
    }

    return std::make_pair(a, b);
}
}  // namespace msa::layout
