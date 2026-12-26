#include <cstring>

#include "msa/common.hpp"
#include "test.hpp"

int main(int argc, char** argv) {
  msa::set_log_level(0);
  msa::set_num_threads(4);
  const char* filter = argc > 1 ? argv[1] : nullptr;
  int failed = 0, run = 0;
  for (const auto& c : msatest::registry()) {
    if (filter && std::strstr(c.name.c_str(), filter) == nullptr) continue;
    ++run;
    try {
      c.fn();
      std::cout << "[ PASS ] " << c.name << "\n";
    } catch (const msatest::Failure& f) {
      ++failed;
      std::cout << "[ FAIL ] " << c.name << ": " << f.message << "\n";
    } catch (const std::exception& e) {
      ++failed;
      std::cout << "[ FAIL ] " << c.name << ": exception: " << e.what() << "\n";
    }
  }
  std::cout << run - failed << "/" << run << " tests passed\n";
  return failed == 0 ? 0 : 1;
}
