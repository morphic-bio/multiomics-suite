// Run record: parameters, seeds, choices, inputs and per-stage timings.
#pragma once

#include <string>
#include <vector>

#include "msa/value.hpp"

namespace msa {

struct StageTiming {
  std::string name;
  double wall_seconds = 0;
  double cpu_seconds = 0;
  double peak_rss_mib = 0;
};

class RunRecord {
 public:
  RunRecord();
  Value& params() { return params_; }
  Value& results() { return results_; }
  Value& inputs() { return inputs_; }
  void add_input(const std::string& role, const std::string& path, bool md5);
  void begin_stage(const std::string& name);
  void end_stage();
  const std::vector<StageTiming>& stages() const { return stages_; }
  Value to_value() const;
  void write_json(const std::string& path) const;
  std::string timing_table() const;

 private:
  Value params_ = Value::dict();
  Value results_ = Value::dict();
  Value inputs_ = Value::dict();
  Value host_start_;
  std::vector<StageTiming> stages_;
  struct Open {
    std::string name;
    double t0_wall, t0_cpu;
  };
  std::vector<Open> open_;  // nested stages are timed separately (inner time is included in outer)
  double run_start_ = 0;
};

// Host facts: load averages, CPU count, memory, and concurrently running STAR processes.
Value host_snapshot();
double wall_clock_seconds();

}  // namespace msa
