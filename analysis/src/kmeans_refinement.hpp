// Concrete Hartigan-Wong transfer rules adapted from kmeans 4.0.7.
// Copyright (c) 2021 Aaron Lun, MIT. Original notice: analysis/licenses/kmeans-MIT.txt.
// Modified: suite point/centroid storage and exhaustive exact closest-two
// initialization with input-index ties; retained transfer and arithmetic order.
#pragma once
#include "kmeans_initialization.hpp"
#include <algorithm>
#include <cstddef>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>
namespace msa::centroids {
struct Points {
  int count; std::size_t dimensions; const double* values;
  int num_observations() const { return count; }
  std::size_t num_dimensions() const { return dimensions; }
  struct Reader {
    const Points* matrix; int current;
    Reader* operator->() { return this; }
    const double* get_observation() { return get_observation(current++); }
    const double* get_observation(int i) const { return matrix->values + std::size_t(i) * matrix->dimensions; }
  };
  Reader new_known_extractor(int start = 0, int = 0) const { return {this, start}; }
};
class UpdateHistory {
private:
    int my_last_observation = 0;

    static constexpr int current_optimal_transfer = -1;
    static constexpr int previous_optimal_transfer = -2;
    static constexpr int ancient_history = -3;

    int my_last_iteration = ancient_history;

public:
    void reset(const int total_obs) {
        if (my_last_iteration > current_optimal_transfer) {
            my_last_observation = total_obs;
            my_last_iteration = previous_optimal_transfer;
        } else if (my_last_iteration == current_optimal_transfer) {

            my_last_iteration = previous_optimal_transfer;
        } else {
            my_last_iteration = ancient_history;
        }
    }

    void set_optimal(const int obs) {
        my_last_observation = obs;
        my_last_iteration = current_optimal_transfer;
    }

    void set_quick(const int iter, const int obs) {
        my_last_iteration = iter;
        my_last_observation = obs;
    }

public:
    bool changed_after(const int iter, const int obs) const {
        if (my_last_iteration == iter) {
            return my_last_observation > obs;
        } else {
            return my_last_iteration > iter;
        }
    }

    bool changed_after_or_at(const int iter, const int obs) const {
        if (my_last_iteration == iter) {
            return my_last_observation >= obs;
        } else {
            return my_last_iteration > iter;
        }
    }

    bool is_live(const int obs) const {
        return changed_after(previous_optimal_transfer, obs);
    }
};
struct TransferState {
  std::vector<int> best_destination_cluster, cluster_sizes;
  std::vector<double> loss_multiplier, gain_multiplier, wcss_loss;
  std::vector<UpdateHistory> update_history;
  int optra_steps_since_last_transfer = 0;
  TransferState(int n, int k):best_destination_cluster(n),cluster_sizes(k),loss_multiplier(k),gain_multiplier(k),wcss_loss(n),update_history(k){}
};
inline double squared_distance_from_cluster(const double* data, const double* center, std::size_t ndim) {
    double output = 0;
    for (std::size_t d = 0; d < ndim; ++d) {
        const double delta = static_cast<double>(data[d]) - center[d];
        output += delta * delta;
    }
    return output;
}
inline void transfer_point(std::size_t ndim, const double* obs_ptr, int obs_id, int l1, int l2,
    double* centers, int* best_cluster, TransferState& work) {

    const double al1 = work.cluster_sizes[l1], alw = al1 - 1;
    const double al2 = work.cluster_sizes[l2], alt = al2 + 1;

    for (std::size_t d = 0; d < ndim; ++d) {
        const double oval = obs_ptr[d];
        auto& c1 = centers[(d + std::size_t(ndim) * l1)];
        c1 = (c1 * al1 - oval) / alw;
        auto& c2 = centers[(d + std::size_t(ndim) * l2)];
        c2 = (c2 * al2 + oval) / alt;
    }

    --work.cluster_sizes[l1];
    ++work.cluster_sizes[l2];

    work.gain_multiplier[l1] = alw / al1;
    work.loss_multiplier[l1] = (alw > 1 ? alw / (alw - 1) : 1e30);
    work.loss_multiplier[l2] = alt / al2;
    work.gain_multiplier[l2] = alt / (alt + 1);

    best_cluster[obs_id] = l2;
    work.best_destination_cluster[obs_id] = l1;
}
inline bool optimal_transfer(const Points& data, TransferState& work, int ncenters,
    double* centers, int* best_cluster, bool all_live) {
    const auto nobs = data.num_observations();
    const auto ndim = data.num_dimensions();
    auto matwork = data.new_known_extractor();

    for (int obs = 0; obs < nobs; ++obs) {
        ++work.optra_steps_since_last_transfer;

        const auto l1 = best_cluster[obs];
        if (work.cluster_sizes[l1] != 1) {
            const auto obs_ptr = matwork->get_observation(obs);

            auto& wcss_loss = work.wcss_loss[obs];
            const auto l1_ptr = centers + (std::size_t(ndim) * l1);
            wcss_loss = squared_distance_from_cluster(obs_ptr, l1_ptr, ndim) * work.loss_multiplier[l1];

            auto l2 = work.best_destination_cluster[obs];
            const auto original_l2 = l2;
            const auto l2_ptr = centers + (std::size_t(ndim) * l2);
            auto wcss_gain = squared_distance_from_cluster(obs_ptr, l2_ptr, ndim) * work.gain_multiplier[l2];

            const auto update_destination_cluster = [&](const int cen) -> void {
                auto cen_ptr = centers + (std::size_t(ndim) * cen);
                auto candidate = squared_distance_from_cluster(obs_ptr, cen_ptr, ndim) * work.gain_multiplier[cen];
                if (candidate < wcss_gain) {
                    wcss_gain = candidate;
                    l2 = cen;
                }
            };

            if (all_live || work.update_history[l1].is_live(obs)) {
                for (int cen = 0; cen < ncenters; ++cen) {
                    if (cen != l1 && cen != original_l2) {
                        update_destination_cluster(cen);
                    }
                }
            } else {
                for (int cen = 0; cen < ncenters; ++cen) {
                    if (cen != l1 && cen != original_l2 && work.update_history[cen].is_live(obs)) {
                        update_destination_cluster(cen);
                    }
                }
            }

            if (wcss_gain >= wcss_loss) {
                work.best_destination_cluster[obs] = l2;
            } else {
                work.optra_steps_since_last_transfer = 0;
                work.update_history[l1].set_optimal(obs);
                work.update_history[l2].set_optimal(obs);
                transfer_point(ndim, obs_ptr, obs, l1, l2, centers, best_cluster, work);
            }
        }

        if (work.optra_steps_since_last_transfer == nobs) {
            return true;
        }
    }

    return false;
}
inline std::pair<bool,bool> quick_transfer(const Points& data, TransferState& work,
    double* centers, int* best_cluster, int quick_iterations) {
    bool had_transfer = false;

    const auto nobs = data.num_observations();
    const auto ndim = data.num_dimensions();
    auto matwork = data.new_known_extractor();

    int steps_since_last_quick_transfer = 0;

    for (int it = 0; it < quick_iterations; ++it) {
        const int prev_it = it - 1;

        for (int obs = 0; obs < nobs; ++obs) {
            ++steps_since_last_quick_transfer;
            const auto l1 = best_cluster[obs];

            if (work.cluster_sizes[l1] != 1) {
                const double* obs_ptr = NULL;

                auto& history1 = work.update_history[l1];
                if (history1.changed_after_or_at(prev_it, obs)) {
                    const auto l1_ptr = centers + (std::size_t(l1) * ndim);
                    obs_ptr = matwork->get_observation(obs);
                    work.wcss_loss[obs] = squared_distance_from_cluster(obs_ptr, l1_ptr, ndim) * work.loss_multiplier[l1];
                }

                const auto l2 = work.best_destination_cluster[obs];
                auto& history2 = work.update_history[l2];
                if (history1.changed_after(prev_it, obs) || history2.changed_after(prev_it, obs)) {
                    if (obs_ptr == NULL) {
                        obs_ptr = matwork->get_observation(obs);
                    }
                    const auto l2_ptr = centers + (std::size_t(l2) * ndim);
                    const auto wcss_gain = squared_distance_from_cluster(obs_ptr, l2_ptr, ndim) * work.gain_multiplier[l2];

                    if (wcss_gain < work.wcss_loss[obs]) {
                        had_transfer = true;
                        steps_since_last_quick_transfer = 0;
                        history1.set_quick(it, obs);
                        history2.set_quick(it, obs);
                        transfer_point(ndim, obs_ptr, obs, l1, l2, centers, best_cluster, work);
                    }
               }
           }

           if (steps_since_last_quick_transfer == nobs) {

               return std::make_pair(had_transfer, false);
           }
        }
    }

    return std::make_pair(had_transfer, true);
}
struct Details { std::vector<int> sizes; int iterations = 0, status = 0; };
struct Result { std::vector<int> clusters; std::vector<double> centers; Details details; };
inline void recompute_centers(const Points& data, int k, double* centers, const int* clusters, const std::vector<int>& sizes) {
  const auto dimensions = data.dimensions;
  std::fill_n(centers, dimensions * k, 0.);
  for(int i=0;i<data.count;++i)for(std::size_t d=0;d<dimensions;++d)
    centers[d + dimensions * clusters[i]] += data.values[std::size_t(i) * dimensions + d];
  for(int c=0;c<k;++c)if(sizes[c])for(std::size_t d=0;d<dimensions;++d)centers[d + dimensions * c] /= sizes[c];
}
inline Result compute(const Points& data, int requested, uint64_t seed, int threads,
    int maximum_iterations = 100, int quick_iterations = 50, bool quit_on_quick_failure = false) {
  Result out;out.clusters.resize(data.count);out.centers.resize(std::size_t(requested) * data.dimensions);
  const int k=initialize(data.count,static_cast<int>(data.dimensions),requested,data.values,seed,out.centers.data(),threads);
  if(k<=1||k>=data.count) {
    if(k==1) {
      out.details.sizes={data.count};
      std::fill_n(out.centers.data(),data.dimensions,0.);
      for(int i=0;i<data.count;++i)for(std::size_t d=0;d<data.dimensions;++d)out.centers[d]+=data.values[std::size_t(i)*data.dimensions+d];
      for(std::size_t d=0;d<data.dimensions;++d)out.centers[d]/=data.count;
    }else if(k>=data.count) {
      out.details.sizes.assign(k,0);std::fill_n(out.details.sizes.begin(),data.count,1);std::iota(out.clusters.begin(),out.clusters.end(),0);
      std::copy_n(data.values,std::size_t(data.count)*data.dimensions,out.centers.data());
    }
    out.details.sizes.resize(requested);return out;
  }
  TransferState work(data.count,k);
  workers::parallelize_range(threads,data.count,[&](int,int start,int length){
    for(int i=start;i<start+length;++i){
      std::pair<double,int> first{std::numeric_limits<double>::max(),std::numeric_limits<int>::max()},second=first;
      for(int c=0;c<k;++c){
        std::pair<double,int> candidate{squared_distance_from_cluster(data.values+std::size_t(i)*data.dimensions,out.centers.data()+std::size_t(c)*data.dimensions,data.dimensions),c};
        if(candidate<first){second=first;first=candidate;}else if(candidate<second)second=candidate;
      }
      out.clusters[i]=first.second;work.best_destination_cluster[i]=second.second;
    }
  });
  for(int cluster:out.clusters)++work.cluster_sizes[cluster];
  recompute_centers(data,k,out.centers.data(),out.clusters.data(),work.cluster_sizes);
  for(int c=0;c<k;++c){const double number=work.cluster_sizes[c];work.gain_multiplier[c]=number/(number+1);work.loss_multiplier[c]=number>1?number/(number-1):1e30;}
  int iteration=0,status=0;
  for(;iteration<maximum_iterations;++iteration){
    if(optimal_transfer(data,work,k,out.centers.data(),out.clusters.data(),iteration==0))break;
    const auto quick=quick_transfer(data,work,out.centers.data(),out.clusters.data(),quick_iterations);
    recompute_centers(data,k,out.centers.data(),out.clusters.data(),work.cluster_sizes);
    if(quick.second){if(quit_on_quick_failure){status=4;break;}}else if(k==2)break;
    if(quick.first)work.optra_steps_since_last_transfer=0;
    for(auto& history:work.update_history)history.reset(data.count);
  }
  if(iteration==maximum_iterations)status=2;else ++iteration;
  out.details={std::move(work.cluster_sizes),iteration,status};out.details.sizes.resize(requested);return out;
}
}  // namespace msa::centroids
