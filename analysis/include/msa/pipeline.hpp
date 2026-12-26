// The `run` command: counts and fragments to results.
#pragma once

#include <cstdint>
#include <string>

#include "msa/cli_args.hpp"

namespace msa {

std::string run_usage();
int run_pipeline(const Args& args, const Value& spec = Value());
void validate_pipeline_options(const Args& args);

// What a planner needs from the resolved options, without opening an input: the peak-marker test,
// whether a step is defined on one whole fragment file, and the run's seed.
struct PipelinePlanFacts {
  std::string atac_markers;
  bool reads_whole_fragment_input = false;
  uint64_t seed = 0;
};
PipelinePlanFacts pipeline_plan_facts(const Args& args);

}  // namespace msa
