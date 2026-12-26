// Minimal self-registering unit-test harness (no external framework).
#pragma once

#include <cmath>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace msatest {

struct Case {
  std::string name;
  std::function<void()> fn;
};

inline std::vector<Case>& registry() {
  static std::vector<Case> r;
  return r;
}

struct Register {
  Register(const char* name, std::function<void()> fn) { registry().push_back({name, std::move(fn)}); }
};

struct Failure {
  std::string message;
};

inline std::string where(const char* file, int line) {
  std::ostringstream o;
  o << file << ":" << line;
  return o.str();
}

}  // namespace msatest

#define MSA_CAT2(a, b) a##b
#define MSA_CAT(a, b) MSA_CAT2(a, b)
#define TEST(name)                                                                  \
  static void MSA_CAT(test_fn_, name)();                                            \
  static msatest::Register MSA_CAT(test_reg_, name)(#name, MSA_CAT(test_fn_, name)); \
  static void MSA_CAT(test_fn_, name)()

#define CHECK(cond)                                                                                 \
  do {                                                                                              \
    if (!(cond)) throw msatest::Failure{msatest::where(__FILE__, __LINE__) + ": CHECK(" #cond ")"}; \
  } while (0)

#define CHECK_EQ(a, b)                                                                             \
  do {                                                                                             \
    auto _va = (a);                                                                                \
    auto _vb = (b);                                                                                \
    if (!(_va == _vb)) {                                                                           \
      std::ostringstream _o;                                                                       \
      _o << msatest::where(__FILE__, __LINE__) << ": CHECK_EQ(" #a ", " #b ") " << _va << " vs " << _vb; \
      throw msatest::Failure{_o.str()};                                                            \
    }                                                                                              \
  } while (0)

#define CHECK_NEAR(a, b, tol)                                                                         \
  do {                                                                                                \
    double _va = (a), _vb = (b);                                                                      \
    if (!(std::fabs(_va - _vb) <= (tol))) {                                                           \
      std::ostringstream _o;                                                                          \
      _o << msatest::where(__FILE__, __LINE__) << ": CHECK_NEAR(" #a ", " #b ") " << _va << " vs " << _vb; \
      throw msatest::Failure{_o.str()};                                                               \
    }                                                                                                 \
  } while (0)
