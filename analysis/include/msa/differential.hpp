// Native analysis adapters; statistical fitting belongs to the pinned RapidGLM library.
#pragma once
#include "msa/cli_args.hpp"

namespace msa {
std::string differential_usage();
int run_differential(const Args& args);
bool rapidglm_enabled();
// The tag of the pinned RapidGLM release, as records name it.
const char* rapidglm_tag();
}  // namespace msa
