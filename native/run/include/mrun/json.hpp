// A small insertion-ordered JSON value for records written by count (the run record,
// the processing runtime record, summaries). Reading uses boost::property_tree.
#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace mrun {

class Json {
 public:
  enum class Kind { Null, Bool, Int, Float, String, Raw, Array, Object };

  Json() = default;
  Json(bool v) : kind_(Kind::Bool), b_(v) {}                                 // NOLINT
  Json(int v) : kind_(Kind::Int), i_(v) {}                                   // NOLINT
  Json(int64_t v) : kind_(Kind::Int), i_(v) {}                               // NOLINT
  Json(uint64_t v) : kind_(Kind::Int), i_(static_cast<int64_t>(v)) {}        // NOLINT
  Json(double v) : kind_(Kind::Float), f_(v) {}                              // NOLINT
  Json(const char* v) : kind_(Kind::String), s_(v) {}                        // NOLINT
  Json(std::string v) : kind_(Kind::String), s_(std::move(v)) {}            // NOLINT
  Json(const std::vector<std::string>& v);                                   // NOLINT: array of strings

  static Json object();
  static Json array();
  // Already-serialised JSON, inserted verbatim (for example a compiled-in component report).
  static Json raw(std::string text);

  Json& set(const std::string& key, Json value);  // replaces an existing key in place
  Json& push(Json value);
  Json* find(const std::string& key);
  const Json* find(const std::string& key) const;
  Kind kind() const { return kind_; }
  const std::string& string() const { return s_; }
  std::vector<Json>& items() { return items_; }

  std::string dump(int indent = 2) const;

 private:
  void write(std::string& out, int indent, int depth) const;
  Kind kind_ = Kind::Null;
  bool b_ = false;
  int64_t i_ = 0;
  double f_ = 0;
  std::string s_;
  std::vector<std::pair<std::string, Json>> fields_;
  std::vector<Json> items_;
};

// The top-level member `key` of a compact JSON object text, as raw JSON (balanced braces or
// brackets, string aware); empty when absent.
std::string json_member(const std::string& object_text, const std::string& key);

// The elements of a JSON array text, each as raw JSON (string aware); empty when not an array.
std::vector<std::string> json_array_items(const std::string& array_text);

}  // namespace mrun
