#include "msa/value.hpp"

#include <cmath>
#include <cstdio>

namespace msa {

Value& Value::operator[](const std::string& key) {
  if (kind_ == Kind::Null) kind_ = Kind::Dict;
  for (auto& kv : dict_) {
    if (kv.first == key) return kv.second;
  }
  dict_.emplace_back(key, Value());
  return dict_.back().second;
}

const Value* Value::find(const std::string& key) const {
  for (const auto& kv : dict_) {
    if (kv.first == key) return &kv.second;
  }
  return nullptr;
}

std::string json_escape(const std::string& s) {
  std::string out;
  out.reserve(s.size() + 2);
  for (unsigned char c : s) {
    switch (c) {
      case '"': out += "\\\""; break;
      case '\\': out += "\\\\"; break;
      case '\n': out += "\\n"; break;
      case '\t': out += "\\t"; break;
      case '\r': out += "\\r"; break;
      default:
        if (c < 0x20) {
          char buf[8];
          std::snprintf(buf, sizeof(buf), "\\u%04x", c);
          out += buf;
        } else {
          out.push_back(static_cast<char>(c));
        }
    }
  }
  return out;
}

namespace {
void append_double(std::string& out, double v) {
  if (!std::isfinite(v)) {
    out += "null";
    return;
  }
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.10g", v);
  out += buf;
}
void newline(std::string& out, int indent, int depth) {
  if (indent <= 0) return;
  out.push_back('\n');
  out.append(static_cast<size_t>(indent * depth), ' ');
}
}  // namespace

void Value::write_json(std::string& out, int indent, int depth) const {
  switch (kind_) {
    case Kind::Null: out += "null"; break;
    case Kind::Bool: out += b_ ? "true" : "false"; break;
    case Kind::Int: out += std::to_string(i_); break;
    case Kind::Float: append_double(out, f_); break;
    case Kind::String: out += "\"" + json_escape(s_) + "\""; break;
    case Kind::IntArray: {
      out += "[";
      for (size_t i = 0; i < ia_.size(); ++i) out += (i ? ", " : "") + std::to_string(ia_[i]);
      out += "]";
      break;
    }
    case Kind::FloatArray: {
      out += "[";
      for (size_t i = 0; i < fa_.size(); ++i) {
        if (i) out += ", ";
        append_double(out, fa_[i]);
      }
      out += "]";
      break;
    }
    case Kind::StringArray: {
      out += "[";
      for (size_t i = 0; i < sa_.size(); ++i) out += (i ? ", \"" : "\"") + json_escape(sa_[i]) + "\"";
      out += "]";
      break;
    }
    case Kind::Dict: {
      out += "{";
      for (size_t i = 0; i < dict_.size(); ++i) {
        if (i) out += ",";
        newline(out, indent, depth + 1);
        out += "\"" + json_escape(dict_[i].first) + "\": ";
        dict_[i].second.write_json(out, indent, depth + 1);
      }
      if (!dict_.empty()) newline(out, indent, depth);
      out += "}";
      break;
    }
  }
}

std::string Value::to_json(int indent) const {
  std::string out;
  write_json(out, indent, 0);
  return out;
}

}  // namespace msa
