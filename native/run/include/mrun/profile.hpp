// Assay profiles: data files (native/run/profiles/*.profile) compiled into the
// executable. A profile names its library types, its defaults, the outputs the
// later stages read, and argv templates rendered into the processing commands.
//
// Template lines hold one option and its values, whitespace separated. A token
// may contain {name} placeholders; a token that is exactly {name} expands to
// every item of a list value. Leading ?conditions select a line:
//   ?key          key is set and not no/0/false
//   ?key=value    key equals value
//   ?key!=value   key differs from value
#pragma once

#include <map>
#include <string>
#include <utility>
#include <vector>

namespace mrun {

struct ProfileCondition {
  std::string key, value;
  enum class Kind { Set, Equal, NotEqual } kind = Kind::Set;
};

struct ProfileLine {
  std::vector<ProfileCondition> conditions;
  std::vector<std::string> tokens;
  int number = 0;
};

struct ProfileCommand {
  std::string name;  // "processing" (STAR with the ATAC host) or a subcommand such as "atac-peak-mex"
  std::vector<ProfileLine> lines;
};

struct Profile {
  std::string name, summary, text, sha256;
  std::vector<std::string> library_types;
  std::map<std::string, std::string> defaults;
  std::vector<std::string> package_arms, analysis;
  std::vector<std::string> mkdirs;                           // templates
  std::vector<std::pair<std::string, std::string>> outputs;  // name -> template
  std::vector<ProfileCommand> commands;
};

// key -> value (a list value has several items; a scalar has one).
using Values = std::map<std::string, std::vector<std::string>>;

Profile parse_profile(const std::string& name, const std::string& text);
const std::vector<Profile>& builtin_profiles();
const Profile& builtin_profile(const std::string& name);

bool condition_holds(const ProfileCondition& condition, const Values& values);
std::string substitute(const std::string& token, const Values& values, const std::string& where);
std::vector<std::string> render_lines(const std::vector<ProfileLine>& lines, const Values& values,
                                      const std::string& where);

}  // namespace mrun
