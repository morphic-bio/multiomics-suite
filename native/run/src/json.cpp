#include "mrun/json.hpp"

#include <cmath>
#include <cstdio>

#include "mrun/util.hpp"

namespace mrun {

Json::Json(const std::vector<std::string>& v) : kind_(Kind::Array) {
  for (const auto& s : v) items_.emplace_back(s);
}

Json Json::object() {
  Json j;
  j.kind_ = Kind::Object;
  return j;
}

Json Json::array() {
  Json j;
  j.kind_ = Kind::Array;
  return j;
}

Json Json::raw(std::string text) {
  Json j;
  j.kind_ = Kind::Raw;
  j.s_ = std::move(text);
  return j;
}

Json& Json::set(const std::string& key, Json value) {
  if (kind_ == Kind::Null) kind_ = Kind::Object;
  for (auto& kv : fields_)
    if (kv.first == key) {
      kv.second = std::move(value);
      return kv.second;
    }
  fields_.emplace_back(key, std::move(value));
  return fields_.back().second;
}

Json& Json::push(Json value) {
  if (kind_ == Kind::Null) kind_ = Kind::Array;
  items_.push_back(std::move(value));
  return items_.back();
}

Json* Json::find(const std::string& key) {
  for (auto& kv : fields_)
    if (kv.first == key) return &kv.second;
  return nullptr;
}

const Json* Json::find(const std::string& key) const {
  for (const auto& kv : fields_)
    if (kv.first == key) return &kv.second;
  return nullptr;
}

std::string Json::dump(int indent) const {
  std::string out;
  write(out, indent, 0);
  out.push_back('\n');
  return out;
}

void Json::write(std::string& out, int indent, int depth) const {
  const std::string pad(static_cast<size_t>(indent * (depth + 1)), ' ');
  const std::string close(static_cast<size_t>(indent * depth), ' ');
  switch (kind_) {
    case Kind::Null: out += "null"; break;
    case Kind::Bool: out += b_ ? "true" : "false"; break;
    case Kind::Int: out += std::to_string(i_); break;
    case Kind::Float: {
      if (!std::isfinite(f_)) {
        out += "null";
        break;
      }
      char buffer[64];
      std::snprintf(buffer, sizeof(buffer), "%.6f", f_);
      out += buffer;
      break;
    }
    case Kind::String: out += json_string(s_); break;
    case Kind::Raw: out += s_; break;
    case Kind::Array: {
      if (items_.empty()) {
        out += "[]";
        break;
      }
      bool scalars = true;
      for (const auto& item : items_) scalars = scalars && item.kind_ != Kind::Array && item.kind_ != Kind::Object;
      if (scalars) {
        out += "[";
        for (size_t i = 0; i < items_.size(); ++i) {
          if (i) out += ", ";
          items_[i].write(out, indent, depth + 1);
        }
        out += "]";
        break;
      }
      out += "[\n";
      for (size_t i = 0; i < items_.size(); ++i) {
        out += pad;
        items_[i].write(out, indent, depth + 1);
        out += i + 1 < items_.size() ? ",\n" : "\n";
      }
      out += close + "]";
      break;
    }
    case Kind::Object: {
      if (fields_.empty()) {
        out += "{}";
        break;
      }
      out += "{\n";
      for (size_t i = 0; i < fields_.size(); ++i) {
        out += pad + json_string(fields_[i].first) + ": ";
        fields_[i].second.write(out, indent, depth + 1);
        out += i + 1 < fields_.size() ? ",\n" : "\n";
      }
      out += close + "}";
      break;
    }
  }
}

std::string json_member(const std::string& text, const std::string& key) {
  const std::string needle = json_string(key) + ":";
  int depth = 0;
  bool in_string = false;
  for (size_t i = 0; i < text.size(); ++i) {
    const char c = text[i];
    if (in_string) {
      if (c == '\\') ++i;
      else if (c == '"') in_string = false;
      continue;
    }
    if (c == '"') {
      if (depth == 1 && text.compare(i, needle.size(), needle) == 0) {
        size_t start = i + needle.size();
        while (start < text.size() && text[start] == ' ') ++start;
        int d = 0;
        bool s = false;
        for (size_t j = start; j < text.size(); ++j) {
          const char x = text[j];
          if (s) {
            if (x == '\\') ++j;
            else if (x == '"') s = false;
            continue;
          }
          if (x == '"') s = true;
          else if (x == '{' || x == '[') ++d;
          else if (x == '}' || x == ']') {
            if (d == 0) return text.substr(start, j - start);
            if (--d == 0) return text.substr(start, j - start + 1);
          } else if (x == ',' && d == 0) {
            return text.substr(start, j - start);
          }
        }
        return "";
      }
      in_string = true;
      continue;
    }
    if (c == '{' || c == '[') ++depth;
    else if (c == '}' || c == ']') --depth;
  }
  return "";
}

std::vector<std::string> json_array_items(const std::string& text) {
  std::vector<std::string> items;
  size_t i = text.find_first_not_of(" \t\r\n");
  if (i == std::string::npos || text[i] != '[') return items;
  int depth = 0;
  bool in_string = false;
  size_t start = i + 1;
  for (++i; i < text.size(); ++i) {
    const char c = text[i];
    if (in_string) {
      if (c == '\\') ++i;
      else if (c == '"') in_string = false;
      continue;
    }
    if (c == '"') in_string = true;
    else if (c == '{' || c == '[') ++depth;
    else if ((c == '}' || c == ']') && depth > 0) --depth;
    else if ((c == ',' && depth == 0) || (c == ']' && depth == 0)) {
      const std::string item = text.substr(start, i - start);
      if (item.find_first_not_of(" \t\r\n") != std::string::npos) items.push_back(item);
      start = i + 1;
      if (c == ']') break;
    }
  }
  return items;
}

}  // namespace mrun
