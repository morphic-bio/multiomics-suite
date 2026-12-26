#include "mrun/profile.hpp"

#include <sstream>

#include "mrun/util.hpp"

namespace mrun {

// Generated from native/run/profiles/*.profile (embedded_profiles.cpp.in).
const std::vector<std::pair<std::string, std::string>>& embedded_profile_texts();

namespace {

std::vector<std::string> tokens_of(const std::string& line) {
  std::vector<std::string> out;
  std::istringstream in(line);
  std::string token;
  while (in >> token) out.push_back(token);
  return out;
}

ProfileCondition parse_condition(const std::string& token, const std::string& where) {
  ProfileCondition c;
  const std::string body = token.substr(1);
  const size_t ne = body.find("!=");
  const size_t eq = body.find('=');
  if (ne != std::string::npos) {
    c.kind = ProfileCondition::Kind::NotEqual;
    c.key = body.substr(0, ne);
    c.value = body.substr(ne + 2);
  } else if (eq != std::string::npos) {
    c.kind = ProfileCondition::Kind::Equal;
    c.key = body.substr(0, eq);
    c.value = body.substr(eq + 1);
  } else {
    c.key = body;
  }
  if (c.key.empty()) usage_error(where + ": empty condition");
  return c;
}

}  // namespace

Profile parse_profile(const std::string& name, const std::string& text) {
  Profile p;
  p.text = text;
  p.sha256 = sha256_bytes(text);
  const auto lines = split(text, '\n');
  ProfileCommand* command = nullptr;
  bool header = false;
  for (size_t n = 0; n < lines.size(); ++n) {
    const std::string where = "profile " + name + " line " + std::to_string(n + 1);
    const std::string line = trim(lines[n]);
    if (line.empty() || line[0] == '#') continue;
    if (!header) {
      if (line != "multiomics-profile 1") usage_error(where + ": expected 'multiomics-profile 1'");
      header = true;
      continue;
    }
    if (command != nullptr) {
      if (line == "end") {
        command = nullptr;
        continue;
      }
      ProfileLine pl;
      pl.number = static_cast<int>(n + 1);
      for (const auto& token : tokens_of(line)) {
        if (token[0] == '?' && pl.tokens.empty()) pl.conditions.push_back(parse_condition(token, where));
        else pl.tokens.push_back(token);
      }
      if (pl.tokens.empty() || !starts_with(pl.tokens[0], "--")) usage_error(where + ": a line starts with an option");
      command->lines.push_back(pl);
      continue;
    }
    const size_t space = line.find(' ');
    const std::string key = line.substr(0, space);
    const std::string rest = space == std::string::npos ? "" : trim(line.substr(space + 1));
    if (key == "name") {
      p.name = rest;
    } else if (key == "summary") {
      p.summary = rest;
    } else if (key == "libraries") {
      for (const auto& type : split(rest, ';')) p.library_types.push_back(trim(type));
    } else if (key == "default") {
      const auto parts = tokens_of(rest);
      if (parts.size() != 2) usage_error(where + ": default <key> <value>");
      p.defaults[parts[0]] = parts[1];
    } else if (key == "package") {
      p.package_arms = tokens_of(rest);
    } else if (key == "analysis") {
      p.analysis = tokens_of(rest);
    } else if (key == "mkdir") {
      p.mkdirs.push_back(rest);
    } else if (key == "output") {
      const auto parts = tokens_of(rest);
      if (parts.size() != 2) usage_error(where + ": output <name> <template>");
      p.outputs.emplace_back(parts[0], parts[1]);
    } else if (key == "command") {
      p.commands.push_back(ProfileCommand{rest, {}});
      command = &p.commands.back();
    } else {
      usage_error(where + ": unknown directive " + key);
    }
  }
  if (command != nullptr) usage_error("profile " + name + ": command without end");
  if (p.name != name) usage_error("profile " + name + ": name line says " + p.name);
  if (p.commands.empty() || p.commands.front().name != "processing")
    usage_error("profile " + name + ": the first command must be processing");
  return p;
}

const std::vector<Profile>& builtin_profiles() {
  static const std::vector<Profile> profiles = [] {
    std::vector<Profile> out;
    for (const auto& kv : embedded_profile_texts()) out.push_back(parse_profile(kv.first, kv.second));
    return out;
  }();
  return profiles;
}

const Profile& builtin_profile(const std::string& name) {
  for (const auto& p : builtin_profiles())
    if (p.name == name) return p;
  std::string names;
  for (const auto& p : builtin_profiles()) names += (names.empty() ? "" : ", ") + p.name;
  usage_error("unknown profile " + name + " (profiles: " + names + ")");
}

bool condition_holds(const ProfileCondition& c, const Values& values) {
  const auto it = values.find(c.key);
  const std::string value = it == values.end() || it->second.empty() ? "" : join(it->second, ",");
  switch (c.kind) {
    case ProfileCondition::Kind::Set: {
      const std::string v = lower(value);
      return !v.empty() && v != "no" && v != "0" && v != "false";
    }
    case ProfileCondition::Kind::Equal:
      return value == c.value;
    case ProfileCondition::Kind::NotEqual:
      return value != c.value;
  }
  return false;
}

std::string substitute(const std::string& token, const Values& values, const std::string& where) {
  std::string out;
  size_t i = 0;
  while (i < token.size()) {
    const size_t open = token.find('{', i);
    if (open == std::string::npos) {
      out += token.substr(i);
      break;
    }
    const size_t close = token.find('}', open);
    if (close == std::string::npos) usage_error(where + ": unclosed placeholder in " + token);
    out += token.substr(i, open - i);
    const std::string key = token.substr(open + 1, close - open - 1);
    const auto it = values.find(key);
    if (it == values.end() || it->second.empty()) usage_error(where + ": no value for {" + key + "}");
    if (it->second.size() != 1) usage_error(where + ": list value {" + key + "} inside a token");
    out += it->second[0];
    i = close + 1;
  }
  return out;
}

std::vector<std::string> render_lines(const std::vector<ProfileLine>& lines, const Values& values,
                                      const std::string& where) {
  std::vector<std::string> argv;
  for (const auto& line : lines) {
    bool selected = true;
    for (const auto& c : line.conditions) selected = selected && condition_holds(c, values);
    if (!selected) continue;
    const std::string at = where + " line " + std::to_string(line.number);
    for (const auto& token : line.tokens) {
      if (token.size() > 2 && token.front() == '{' && token.back() == '}' &&
          token.find('{', 1) == std::string::npos) {
        const auto it = values.find(token.substr(1, token.size() - 2));
        if (it != values.end() && it->second.size() > 1) {
          argv.insert(argv.end(), it->second.begin(), it->second.end());
          continue;
        }
      }
      argv.push_back(substitute(token, values, at));
    }
  }
  return argv;
}

}  // namespace mrun
