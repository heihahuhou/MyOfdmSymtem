// phy/common/json.h
// Minimal JSON parser/generator (zero dependencies). Purpose: simulation config files, result summary export.
// Supports: object / array / number / string / bool / null, no comments.
#pragma once

#include <cstddef>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace phy::json {

class Value {
 public:
  enum class Type { Null, Bool, Number, String, Array, Object };

  Value() = default;
  static Value make_object();
  static Value make_array();
  static Value make_number(double v);
  static Value make_string(std::string v);
  static Value make_bool(bool v);

  static Value parse(const std::string& text);  // throws std::runtime_error on failure

  Type type() const { return type_; }
  bool is_null() const { return type_ == Type::Null; }
  bool is_object() const { return type_ == Type::Object; }
  bool is_array() const { return type_ == Type::Array; }

  double as_double(double def) const;
  int as_int(int def) const;
  bool as_bool(bool def) const;
  std::string as_string(const std::string& def) const;

  bool has(const std::string& key) const;
  const Value& operator[](const std::string& key) const;  // returns static Null when missing
  const Value& at(std::size_t i) const;                    // returns static Null when out of range
  std::size_t size() const;

  // Writes (object/array)
  void set(const std::string& key, Value v);
  void push(Value v);

  std::string dump(int indent = 2) const;

 private:
  Type type_{Type::Null};
  bool b_{false};
  double num_{0.0};
  std::string str_;
  std::vector<Value> arr_;
  std::map<std::string, Value> obj_;
};

bool load_file(const std::string& path, Value& out, std::string& err);
bool save_file(const std::string& path, const Value& v, int indent = 2);

}  // namespace phy::json
