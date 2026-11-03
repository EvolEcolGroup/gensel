// A minimal test framework for the unit tests of gensel.
#ifndef GENSEL_TEST_MAIN_H
#define GENSEL_TEST_MAIN_H

#include <cmath>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace testing {

struct TestCase {
  const char* name;
  std::function<void()> fn;
};

inline std::vector<TestCase>& registry() {
  static std::vector<TestCase> r;
  return r;
}

struct Register {
  Register(const char* name, std::function<void()> fn) {
    registry().push_back({name, fn});
  }
};

struct Failure {
  std::string msg;
};

inline int& n_checks() {
  static int n = 0;
  return n;
}

} // namespace testing

#define TEST(name)                                                   \
  static void test_##name();                                         \
  static testing::Register register_##name(#name, test_##name);      \
  static void test_##name()

#define CHECK(cond)                                                  \
  do {                                                               \
    testing::n_checks()++;                                           \
    if (!(cond)) {                                                   \
      std::ostringstream os_;                                        \
      os_ << __FILE__ << ":" << __LINE__ << ": CHECK(" #cond ") failed"; \
      throw testing::Failure{os_.str()};                             \
    }                                                                \
  } while (0)

#define CHECK_EQ(a, b)                                               \
  do {                                                               \
    testing::n_checks()++;                                           \
    auto va_ = (a);                                                  \
    auto vb_ = (b);                                                  \
    if (!(va_ == vb_)) {                                             \
      std::ostringstream os_;                                        \
      os_ << __FILE__ << ":" << __LINE__ << ": CHECK_EQ(" #a ", " #b \
          << ") failed: " << va_ << " != " << vb_;                   \
      throw testing::Failure{os_.str()};                             \
    }                                                                \
  } while (0)

#define CHECK_NEAR(a, b, tol)                                        \
  do {                                                               \
    testing::n_checks()++;                                           \
    double va_ = (a);                                                \
    double vb_ = (b);                                                \
    if (!(std::fabs(va_ - vb_) <= (tol))) {                          \
      std::ostringstream os_;                                        \
      os_.precision(17);                                             \
      os_ << __FILE__ << ":" << __LINE__ << ": CHECK_NEAR(" #a ", " #b \
          << ") failed: " << va_ << " != " << vb_;                   \
      throw testing::Failure{os_.str()};                             \
    }                                                                \
  } while (0)

// check that an expression throws a gensel::Error whose message contains
// the given text
#define CHECK_ERROR(expr, text)                                      \
  do {                                                               \
    testing::n_checks()++;                                           \
    bool thrown_ = false;                                            \
    try {                                                            \
      expr;                                                          \
    } catch (const gensel::Error& e_) {                              \
      thrown_ = true;                                                \
      if (std::string(e_.what()).find(text) == std::string::npos) {  \
        std::ostringstream os_;                                      \
        os_ << __FILE__ << ":" << __LINE__ << ": error message '"    \
            << e_.what() << "' does not contain '" << text << "'";   \
        throw testing::Failure{os_.str()};                           \
      }                                                              \
    }                                                                \
    if (!thrown_) {                                                  \
      std::ostringstream os_;                                        \
      os_ << __FILE__ << ":" << __LINE__ << ": " #expr " did not throw"; \
      throw testing::Failure{os_.str()};                             \
    }                                                                \
  } while (0)

#endif
