// Explicit compatibility parameter translation. Resolution never loads biological data.
#pragma once
#include <map>
#include <string>

#include "msa/cli_args.hpp"
#include "msa/value.hpp"

namespace msa {
struct SpecResolution {
  std::map<std::string, std::string> options;
  Value record = Value::dict();
  bool executable = false;
};
SpecResolution resolve_spec(const std::string& path, const Args* overrides = nullptr);
int inspect_spec(const Args& args);
int run_spec(const Args& args);
std::string spec_usage();
}  // namespace msa
