// phy/common/json.cpp
#include "phy/common/json.h"

#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace phy::json {

namespace {

const Value& null_value() {
  static const Value kNull;
  return kNull;
}

}  // namespace

Value Value::make_object() {
  Value v;
  v.type_ = Type::Object;
  return v;
}
Value Value::make_array() {
  Value v;
  v.type_ = Type::Array;
  return v;
}
Value Value::make_number(double x) {
  Value v;
  v.type_ = Type::Number;
  v.num_ = x;
  return v;
}
Value Value::make_string(std::string s) {
  Value v;
  v.type_ = Type::String;
  v.str_ = std::move(s);
  return v;
}
Value Value::make_bool(bool b) {
  Value v;
  v.type_ = Type::Bool;
  v.b_ = b;
  return v;
}

double Value::as_double(double def) const { return type_ == Type::Number ? num_ : def; }
int Value::as_int(int def) const { return type_ == Type::Number ? static_cast<int>(num_) : def; }
bool Value::as_bool(bool def) const { return type_ == Type::Bool ? b_ : def; }
std::string Value::as_string(const std::string& def) const { return type_ == Type::String ? str_ : def; }

bool Value::has(const std::string& key) const { return type_ == Type::Object && obj_.count(key) > 0; }

const Value& Value::operator[](const std::string& key) const {
  if (type_ != Type::Object) return null_value();
  auto it = obj_.find(key);
  return it == obj_.end() ? null_value() : it->second;
}

const Value& Value::at(std::size_t i) const {
  if (type_ != Type::Array || i >= arr_.size()) return null_value();
  return arr_[i];
}

std::size_t Value::size() const {
  if (type_ == Type::Array) return arr_.size();
  if (type_ == Type::Object) return obj_.size();
  return 0;
}

void Value::set(const std::string& key, Value v) {
  type_ = Type::Object;
  obj_[key] = std::move(v);
}
void Value::push(Value v) {
  type_ = Type::Array;
  arr_.push_back(std::move(v));
}

// ---------------------------------------------------------------- serialization

namespace {

std::string escape(const std::string& s) {
  std::string o;
  o.reserve(s.size() + 2);
  for (char c : s) {
    switch (c) {
      case '"': o += "\\\""; break;
      case '\\': o += "\\\\"; break;
      case '\n': o += "\\n"; break;
      case '\r': o += "\\r"; break;
      case '\t': o += "\\t"; break;
      default:
        if (static_cast<unsigned char>(c) < 0x20) {
          char buf[8];
          std::snprintf(buf, sizeof(buf), "\\u%04x", static_cast<unsigned>(c));
          o += buf;
        } else {
          o += c;
        }
    }
  }
  return o;
}

}  // namespace

std::string Value::dump(int indent) const {
  std::string out;
  struct Emitter {
    std::string& o;
    int indent;
    void emit(const Value& v, int lvl) {
      std::string pad(static_cast<size_t>(indent * lvl), ' ');
      std::string pad1(static_cast<size_t>(indent * (lvl + 1)), ' ');
      switch (v.type_) {
        case Type::Null: o += "null"; break;
        case Type::Bool: o += v.b_ ? "true" : "false"; break;
        case Type::Number: {
          char buf[64];
          if (v.num_ == std::floor(v.num_) && std::fabs(v.num_) < 1e15)
            std::snprintf(buf, sizeof(buf), "%.0f", v.num_);
          else
            std::snprintf(buf, sizeof(buf), "%.10g", v.num_);
          o += buf;
          break;
        }
        case Type::String: o += "\"" + escape(v.str_) + "\""; break;
        case Type::Array: {
          if (v.arr_.empty()) {
            o += "[]";
            break;
          }
          o += "[\n";
          for (size_t i = 0; i < v.arr_.size(); ++i) {
            o += pad1;
            emit(v.arr_[i], lvl + 1);
            if (i + 1 < v.arr_.size()) o += ",";
            o += "\n";
          }
          o += pad + "]";
          break;
        }
        case Type::Object: {
          if (v.obj_.empty()) {
            o += "{}";
            break;
          }
          o += "{\n";
          size_t i = 0;
          for (const auto& kv : v.obj_) {
            o += pad1 + "\"" + escape(kv.first) + "\": ";
            emit(kv.second, lvl + 1);
            if (++i < v.obj_.size()) o += ",";
            o += "\n";
          }
          o += pad + "}";
          break;
        }
      }
    }
  } e{out, indent};
  e.emit(*this, 0);
  out += "\n";
  return out;
}

// ---------------------------------------------------------------- parsing

namespace {

class Parser {
 public:
  explicit Parser(const std::string& s) : s_(s) {}

  Value parse_document() {
    skip_ws();
    Value v = parse_value();
    skip_ws();
    if (pos_ != s_.size()) fail("trailing characters");
    return v;
  }

 private:
  [[noreturn]] void fail(const std::string& msg) {
    std::ostringstream os;
    os << "JSON parse error at offset " << pos_ << ": " << msg;
    throw std::runtime_error(os.str());
  }

  void skip_ws() {
    while (pos_ < s_.size()) {
      const char c = s_[pos_];
      if (c == ' ' || c == '\t' || c == '\n' || c == '\r') {
        ++pos_;
      } else {
        break;
      }
    }
  }

  char peek() const { return pos_ < s_.size() ? s_[pos_] : '\0'; }

  void expect(char c) {
    if (peek() != c) fail(std::string("expected '") + c + "'");
    ++pos_;
  }

  Value parse_value() {
    skip_ws();
    const char c = peek();
    switch (c) {
      case '{': return parse_object();
      case '[': return parse_array();
      case '"': return Value::make_string(parse_string());
      case 't':
        expect_word("true");
        return Value::make_bool(true);
      case 'f':
        expect_word("false");
        return Value::make_bool(false);
      case 'n':
        expect_word("null");
        return Value();
      default: return parse_number();
    }
  }

  void expect_word(const char* w) {
    const std::string word(w);
    if (s_.compare(pos_, word.size(), word) != 0) fail("bad literal");
    pos_ += word.size();
  }

  Value parse_object() {
    expect('{');
    Value v = Value::make_object();
    skip_ws();
    if (peek() == '}') {
      ++pos_;
      return v;
    }
    while (true) {
      skip_ws();
      const std::string key = parse_string();
      skip_ws();
      expect(':');
      v.set(key, parse_value());
      skip_ws();
      if (peek() == ',') {
        ++pos_;
        continue;
      }
      expect('}');
      break;
    }
    return v;
  }

  Value parse_array() {
    expect('[');
    Value v = Value::make_array();
    skip_ws();
    if (peek() == ']') {
      ++pos_;
      return v;
    }
    while (true) {
      v.push(parse_value());
      skip_ws();
      if (peek() == ',') {
        ++pos_;
        continue;
      }
      expect(']');
      break;
    }
    return v;
  }

  std::string parse_string() {
    expect('"');
    std::string o;
    while (true) {
      if (pos_ >= s_.size()) fail("unterminated string");
      const char c = s_[pos_++];
      if (c == '"') break;
      if (c != '\\') {
        o += c;
        continue;
      }
      if (pos_ >= s_.size()) fail("bad escape");
      const char e = s_[pos_++];
      switch (e) {
        case '"': o += '"'; break;
        case '\\': o += '\\'; break;
        case '/': o += '/'; break;
        case 'b': o += '\b'; break;
        case 'f': o += '\f'; break;
        case 'n': o += '\n'; break;
        case 'r': o += '\r'; break;
        case 't': o += '\t'; break;
        case 'u': {
          if (pos_ + 4 > s_.size()) fail("bad \\u escape");
          unsigned code = 0;
          for (int i = 0; i < 4; ++i) {
            const char h = s_[pos_++];
            code <<= 4;
            if (h >= '0' && h <= '9') code |= static_cast<unsigned>(h - '0');
            else if (h >= 'a' && h <= 'f') code |= static_cast<unsigned>(h - 'a' + 10);
            else if (h >= 'A' && h <= 'F') code |= static_cast<unsigned>(h - 'A' + 10);
            else fail("bad hex digit");
          }
          // BMP only, UTF-8 encoded
          if (code < 0x80) {
            o += static_cast<char>(code);
          } else if (code < 0x800) {
            o += static_cast<char>(0xC0 | (code >> 6));
            o += static_cast<char>(0x80 | (code & 0x3F));
          } else {
            o += static_cast<char>(0xE0 | (code >> 12));
            o += static_cast<char>(0x80 | ((code >> 6) & 0x3F));
            o += static_cast<char>(0x80 | (code & 0x3F));
          }
          break;
        }
        default: fail("unknown escape");
      }
    }
    return o;
  }

  Value parse_number() {
    const size_t start = pos_;
    if (peek() == '-' || peek() == '+') ++pos_;
    while (pos_ < s_.size() &&
           (std::isdigit(static_cast<unsigned char>(s_[pos_])) || s_[pos_] == '.' || s_[pos_] == 'e' ||
            s_[pos_] == 'E' || s_[pos_] == '-' || s_[pos_] == '+'))
      ++pos_;
    if (pos_ == start) fail("unexpected character");
    const std::string num = s_.substr(start, pos_ - start);
    try {
      return Value::make_number(std::stod(num));
    } catch (...) {
      fail("bad number '" + num + "'");
    }
  }

  const std::string& s_;
  size_t pos_{0};
};

}  // namespace

Value Value::parse(const std::string& text) {
  Parser p(text);
  return p.parse_document();
}

bool load_file(const std::string& path, Value& out, std::string& err) {
  std::ifstream f(path, std::ios::binary);
  if (!f) {
    err = "cannot open file: " + path;
    return false;
  }
  std::ostringstream ss;
  ss << f.rdbuf();
  try {
    out = Value::parse(ss.str());
    return true;
  } catch (const std::exception& e) {
    err = std::string("JSON error in ") + path + ": " + e.what();
    return false;
  }
}

bool save_file(const std::string& path, const Value& v, int indent) {
  std::ofstream f(path, std::ios::binary);
  if (!f) return false;
  f << v.dump(indent);
  return static_cast<bool>(f);
}

}  // namespace phy::json
