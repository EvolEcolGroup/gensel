// Runs the unit tests (all, or those whose name contains an argument).
#include <cstring>

#include "test_main.h"

int main(int argc, char** argv) {
  int n_run = 0, n_failed = 0;
  for (const testing::TestCase& t : testing::registry()) {
    bool selected = (argc < 2);
    for (int i = 1; i < argc; i++) {
      if (std::strstr(t.name, argv[i]) != nullptr) selected = true;
    }
    if (!selected) continue;
    n_run++;
    try {
      t.fn();
      std::cout << "[ ok ] " << t.name << "\n";
    } catch (const testing::Failure& f) {
      n_failed++;
      std::cout << "[FAIL] " << t.name << ": " << f.msg << "\n";
    } catch (const std::exception& e) {
      n_failed++;
      std::cout << "[FAIL] " << t.name << ": unexpected exception: " << e.what()
                << "\n";
    }
  }
  std::cout << n_run << " tests, " << testing::n_checks() << " checks, "
            << n_failed << " failed\n";
  return (n_failed == 0 && n_run > 0) ? 0 : 1;
}
