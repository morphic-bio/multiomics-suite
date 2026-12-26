// Command-line argument parsing for multiomics-analyze: --key value and --key=value.
#pragma once

#include <map>
#include <set>
#include <string>
#include <vector>

#include "msa/value.hpp"

namespace msa {

class Args {
 public:
  Args(int argc, char** argv, int start);
  explicit Args(const std::map<std::string, std::string>& options);

  bool has(const std::string& key) const;
  std::string get(const std::string& key, const std::string& def) const;
  std::string require(const std::string& key) const;
  double get_double(const std::string& key, double def) const;
  int64_t get_int(const std::string& key, int64_t def) const;
  bool get_bool(const std::string& key, bool def) const;
  std::vector<std::string> get_list(const std::string& key) const;  // comma-separated

  // Keys given on the command line that no code path read (reported, never ignored silently).
  std::vector<std::string> unused() const;
  // All options as given, for the run record.
  Value as_value() const;

 private:
  std::map<std::string, std::string> kv_;
  std::vector<std::string> order_;
  mutable std::set<std::string> used_;
};

}  // namespace msa
