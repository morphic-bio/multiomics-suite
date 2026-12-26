// Ordered parallel UMAP update schedule adapted from umappp 3.3.2.
// Copyright (c) 2022 Aaron Lun, BSD-2-Clause. Licence retained at
// analysis/licenses/umappp-BSD-2-Clause.txt. Modified: concrete suite epoch
// and pending-update storage, no generic sizing/random/package interfaces.
#pragma once
#include "umap_layout.hpp"
#include "msa/random.hpp"
#include <atomic>
#include <condition_variable>
#include <mutex>
#include <thread>
namespace msa::layout {
constexpr int skip_ns_sentinel = -1;

constexpr int busy_wait_spin_limit = 4096;

inline void busy_wait_step(int& spins) {
    if (spins < busy_wait_spin_limit) {
        ++spins;
    } else {
        std::this_thread::yield();
    }
}

struct PendingUpdate {
    std::vector<int> negative_sample_selections;
    std::vector<int> negative_sample_count;
    int observation;
    std::size_t edge_target_index_start;
    double alpha;
};

struct WorkerState {
    std::size_t num_dim;
    double* embedding;
    const Epochs* setup;
    double a;
    double b;
    double gamma;
    std::vector<double> self_modified;
};

inline void update_vertex(const PendingUpdate& input, WorkerState& state) {

    const auto source = state.embedding + (std::size_t(input.observation) * state.num_dim);
    std::copy_n(source, state.num_dim, state.self_modified.data());

    std::size_t position = 0;
    const auto num_neighbors = input.negative_sample_count.size();
    for (std::size_t n = 0; n < num_neighbors; ++n) {
        const auto number = input.negative_sample_count[n];
        if (number == skip_ns_sentinel) {
            continue;
        }

        {
            const auto left = state.self_modified.data();
            const auto j = (n + input.edge_target_index_start);
            const auto right = state.embedding + (std::size_t(state.setup->edge_targets[j]) * state.num_dim);

            const double dist2 = squared_distance(left, right, state.num_dim);
            const double pd2b = std::pow(dist2, state.b);
            const double grad_coef = (-2 * state.a * state.b * pd2b) / (dist2 * (state.a * pd2b + 1.0));

            for (std::size_t d = 0; d < state.num_dim; ++d) {
                auto& l = left[d];
                auto& r = right[d];
                const double gradient = input.alpha * clip(grad_coef * (l - r));
                l += gradient;
                r -= gradient;
            }
        }

        auto s = position;
        position += number;
        for (; s < position; ++s) {
            const auto left = state.self_modified.data();
            const auto right = state.embedding + (std::size_t(input.negative_sample_selections[s]) * state.num_dim);

            const double dist2 = squared_distance(left, right, state.num_dim);
            const double grad_coef = 2 * state.gamma * state.b / ((0.001 + dist2) * (state.a * std::pow(dist2, state.b) + 1.0));

            for (std::size_t d = 0; d < state.num_dim; ++d) {
                left[d] += input.alpha * clip(grad_coef * (left[d] - right[d]));
            }
        }
    }

    std::copy(state.self_modified.begin(), state.self_modified.end(), source);
}

class LayoutWorker {
private:
    struct SyncData {
        std::atomic<bool> ready = false;
        bool finished = false;
        bool active = false;
    };

    SyncData* my_sync;
    std::thread my_worker;
    PendingUpdate* my_input;

public:
    void run(PendingUpdate& input) {
        my_input = &input;
        my_sync->ready.store(true, std::memory_order_release);
    }

    void wait() {
        int spins = 0;
        while (my_sync->ready.load(std::memory_order_acquire)) {
            busy_wait_step(spins);
        }
    }

public:
    LayoutWorker(const WorkerState& x) {
        std::mutex init_mut;
        std::condition_variable init_cv;
        bool initialized = false;

        my_worker = std::thread([&]() -> void {
            SyncData sync;
            WorkerState state(x);

            {
                std::lock_guard ilck(init_mut);
                initialized = true;
                my_sync = &sync;
                init_cv.notify_one();
            }

            while (true) {
                int spins = 0;
                while (!sync.ready.load(std::memory_order_acquire)) {
                    busy_wait_step(spins);
                }
                if (sync.finished) {
                    break;
                }
                update_vertex(*my_input, state);
                sync.ready.store(false, std::memory_order_release);
            }
        });

        std::unique_lock ilck(init_mut);
        init_cv.wait(ilck, [&]() -> bool { return initialized; });
    }

public:
    ~LayoutWorker() {
        if (my_sync != NULL) {
            wait();
            my_sync->finished = true;
            my_sync->ready.store(true, std::memory_order_release);
        }
        my_worker.join();
    }

    LayoutWorker& operator=(LayoutWorker&&) = default;
    LayoutWorker(LayoutWorker&&) = default;
    LayoutWorker& operator=(const LayoutWorker&) = delete;
    LayoutWorker(const LayoutWorker&) = delete;
};

inline void optimize_parallel(
    const std::size_t num_dim,
    double* const embedding,
    Epochs& setup,
    const double a,
    const double b,
    const double gamma,
    const double initial_alpha,
    std::mt19937_64& rng,
    const int epoch_limit,
    const int nthreads
) {

    auto& n = setup.current_epoch;
    const auto num_epochs = setup.total_epochs;

    WorkerState state;
    state.num_dim = num_dim;
    state.embedding = embedding;
    state.setup = &setup;
    state.a = a;
    state.b = b;
    state.gamma = gamma;
    state.self_modified.resize(state.num_dim);

    std::vector<LayoutWorker > pool;
    pool.reserve(nthreads - 1);
    for (int t = 0; t < nthreads - 1; ++t) {
        pool.emplace_back(state);
    }

    auto raw_inputs = std::vector<PendingUpdate>(nthreads);
    PendingUpdate* main_input = &(raw_inputs.back());
    std::vector<PendingUpdate*> pool_inputs;
    pool_inputs.reserve(nthreads - 1);
    for (int t = 0; t < nthreads - 1; ++t) {
        pool_inputs.push_back(&(raw_inputs[t]));
    }

    const int num_obs = setup.cumulative_num_edges.size() - 1;
    std::vector<int> last_touched_iteration(num_obs);
    std::vector<unsigned char> touch_type(num_obs);

    for (; n < epoch_limit; ++n) {
        const double epoch = n;
        const double alpha = initial_alpha * (1.0 - epoch / num_epochs);

        int base_iteration = 1;
        std::fill(last_touched_iteration.begin(), last_touched_iteration.end(), 0);

        int used_threads = 0;
        int i = 0;
        while (i < num_obs) {
            bool is_clear = true;

            for (int t = used_threads; t < nthreads; ++t) {
                auto& input = *main_input;
                input.alpha = alpha;
                input.observation = i;

                auto& ns_selections = input.negative_sample_selections;
                ns_selections.clear();
                auto& ns_count = input.negative_sample_count;
                ns_count.clear();

                const int self_iteration = i + 1;
                constexpr unsigned char READONLY = 0;
                constexpr unsigned char WRITE = 1;

                {
                    auto& touched = last_touched_iteration[i];
                    auto& ttype = touch_type[i];

                    if (touched >= base_iteration) {
                        is_clear = false;

                    }
                    touched = self_iteration;
                    ttype = WRITE;
                }

                const auto start = setup.cumulative_num_edges[i], end = setup.cumulative_num_edges[i + 1];
                input.edge_target_index_start = start;
                for (auto j = start; j < end; ++j) {
                    if (setup.epoch_of_next_sample[j] > epoch) {
                        ns_count.push_back(skip_ns_sentinel);
                        continue;
                    }

                    {
                        const auto neighbor = setup.edge_targets[j];
                        auto& touched = last_touched_iteration[neighbor];
                        auto& ttype = touch_type[neighbor];

                        if (touched >= base_iteration) {
                            if (touched != self_iteration) {
                                is_clear = false;

                            }
                        }
                        touched = self_iteration;
                        ttype = WRITE;
                    }

                    const auto prior_size = ns_selections.size();
                    const double epochs_per_negative_sample = setup.epochs_per_sample[j] / setup.negative_sample_rate;
                    const int num_neg_samples = (epoch - setup.epoch_of_next_negative_sample[j]) / epochs_per_negative_sample;

                    for (int p = 0; p < num_neg_samples; ++p) {
                        const int sampled = random::discrete_uniform(rng, num_obs);
                        if (sampled == i) {
                            continue;
                        }
                        ns_selections.push_back(sampled);

                        auto& touched = last_touched_iteration[sampled];
                        auto& ttype = touch_type[sampled];

                        if (touched >= base_iteration) {
                            if (touched != self_iteration) {
                                if (ttype == WRITE) {
                                    is_clear = false;

                                }
                            }
                        } else {

                            ttype = READONLY;
                            touched = self_iteration;
                        }
                    }

                    ns_count.push_back(ns_selections.size() - prior_size);
                    setup.epoch_of_next_sample[j] += setup.epochs_per_sample[j];
                    setup.epoch_of_next_negative_sample[j] += num_neg_samples * epochs_per_negative_sample;
                }

                if (!is_clear) {

                    for (auto s : ns_selections) {
                        auto& touched = last_touched_iteration[s];
                        if (touched != self_iteration) {
                            touched = self_iteration;
                            touch_type[s] = READONLY;
                        }
                    }
                    break;
                }

                if (t + 1 == nthreads) {

                    update_vertex(*main_input, state);
                } else {
                    std::swap(pool_inputs[t], main_input);
                    pool[t].run(*(pool_inputs[t]));
                    ++used_threads;
                }

                ++i;
                if (i == num_obs) {
                    break;
                }
            }

            for (int t = 0; t < used_threads; ++t) {
                pool[t].wait();
            }

            base_iteration = i + 1;

            if (!is_clear) {
                std::swap(pool_inputs[0], main_input);
                pool[0].run(*(pool_inputs[0]));
                used_threads = 1;
                ++i;
            } else {
                used_threads = 0;
            }
        }

        for (int t = 0; t < used_threads; ++t) {
            pool[t].wait();
        }
    }

    return;

}
}  // namespace msa::layout
