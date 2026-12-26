#include "msa/cli_args.hpp"

#include <cstdlib>

#include "msa/common.hpp"

namespace msa {

Args::Args(const std::map<std::string, std::string>& options) : kv_(options) {
  for (const auto& kv : options) order_.push_back(kv.first);
}

Args::Args(int argc, char** argv, int start) {
  for (int i = start; i < argc; ++i) {
    std::string a = argv[i];
    if (!starts_with(a, "--")) fail("unexpected argument: " + a);
    a = a.substr(2);
    std::string value = "true";
    const auto eq = a.find('=');
    if (eq != std::string::npos) {
      value = a.substr(eq + 1);
      a = a.substr(0, eq);
    } else if (i + 1 < argc && !starts_with(argv[i + 1], "--")) {
      value = argv[++i];
    }
    if (!kv_.count(a)) order_.push_back(a);
    kv_[a] = value;
  }
}

bool Args::has(const std::string& key) const {
  used_.insert(key);
  return kv_.count(key) > 0;
}

std::string Args::get(const std::string& key, const std::string& def) const {
  used_.insert(key);
  auto it = kv_.find(key);
  return it == kv_.end() ? def : it->second;
}

std::string Args::require(const std::string& key) const {
  used_.insert(key);
  auto it = kv_.find(key);
  if (it == kv_.end()) fail("missing required option --" + key);
  return it->second;
}

double Args::get_double(const std::string& key, double def) const {
  const std::string v = get(key, "");
  if (v.empty()) return def;
  char* e = nullptr;
  const double d = std::strtod(v.c_str(), &e);
  if (*e != '\0') fail("--" + key + " expects a number, got " + v);
  return d;
}

int64_t Args::get_int(const std::string& key, int64_t def) const {
  const std::string v = get(key, "");
  if (v.empty()) return def;
  char* e = nullptr;
  const long long d = std::strtoll(v.c_str(), &e, 10);
  if (*e != '\0') fail("--" + key + " expects an integer, got " + v);
  return d;
}

bool Args::get_bool(const std::string& key, bool def) const {
  const std::string v = to_lower(get(key, def ? "true" : "false"));
  if (v == "true" || v == "yes" || v == "1" || v == "on") return true;
  if (v == "false" || v == "no" || v == "0" || v == "off" || v == "none") return false;
  fail("--" + key + " expects yes/no, got " + v);
}

std::vector<std::string> Args::get_list(const std::string& key) const {
  const std::string v = get(key, "");
  std::vector<std::string> out;
  if (v.empty()) return out;
  for (auto& s : split(v, ',')) {
    s = trim(s);
    if (!s.empty()) out.push_back(s);
  }
  return out;
}

std::vector<std::string> Args::unused() const {
  std::vector<std::string> out;
  for (const auto& k : order_)
    if (!used_.count(k)) out.push_back(k);
  return out;
}

Value Args::as_value() const {
  Value v = Value::dict();
  for (const auto& k : order_) v[k] = kv_.at(k);
  return v;
}

}  // namespace msa
