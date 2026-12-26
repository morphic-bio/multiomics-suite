// A small insertion-ordered value tree used for .uns and the JSON run record.
#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace msa {

class Value {
 public:
  enum class Kind { Null, Bool, Int, Float, String, IntArray, FloatArray, StringArray, Dict };

  Value() = default;
  Value(bool v) : kind_(Kind::Bool), b_(v) {}                        // NOLINT
  Value(int v) : kind_(Kind::Int), i_(v) {}                          // NOLINT
  Value(int64_t v) : kind_(Kind::Int), i_(v) {}                      // NOLINT
  Value(uint64_t v) : kind_(Kind::Int), i_(static_cast<int64_t>(v)) {}  // NOLINT
  Value(double v) : kind_(Kind::Float), f_(v) {}                     // NOLINT
  Value(const char* v) : kind_(Kind::String), s_(v) {}               // NOLINT
  Value(std::string v) : kind_(Kind::String), s_(std::move(v)) {}    // NOLINT
  Value(std::vector<int64_t> v) : kind_(Kind::IntArray), ia_(std::move(v)) {}      // NOLINT
  Value(std::vector<double> v) : kind_(Kind::FloatArray), fa_(std::move(v)) {}     // NOLINT
  Value(std::vector<std::string> v) : kind_(Kind::StringArray), sa_(std::move(v)) {}  // NOLINT

  static Value dict() {
    Value v;
    v.kind_ = Kind::Dict;
    return v;
  }

  Kind kind() const { return kind_; }
  bool is_dict() const { return kind_ == Kind::Dict; }

  // Dict access: inserts a Null entry (converted to dict on first use) if missing.
  Value& operator[](const std::string& key);
  const Value* find(const std::string& key) const;
  const std::vector<std::pair<std::string, Value>>& items() const { return dict_; }

  bool as_bool() const { return b_; }
  int64_t as_int() const { return kind_ == Kind::Float ? static_cast<int64_t>(f_) : i_; }
  double as_float() const { return kind_ == Kind::Int ? static_cast<double>(i_) : f_; }
  const std::string& as_string() const { return s_; }
  const std::vector<int64_t>& as_int_array() const { return ia_; }
  const std::vector<double>& as_float_array() const { return fa_; }
  const std::vector<std::string>& as_string_array() const { return sa_; }

  std::string to_json(int indent = 2) const;

 private:
  void write_json(std::string& out, int indent, int depth) const;

  Kind kind_ = Kind::Null;
  bool b_ = false;
  int64_t i_ = 0;
  double f_ = 0.0;
  std::string s_;
  std::vector<int64_t> ia_;
  std::vector<double> fa_;
  std::vector<std::string> sa_;
  std::vector<std::pair<std::string, Value>> dict_;
};

std::string json_escape(const std::string& s);

}  // namespace msa
