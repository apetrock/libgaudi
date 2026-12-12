#include "gaudi/test/test.hpp"
#include "gaudi/test/view_framing_tests.hpp"

int main() {
  auto result = gaudi::test::Registry::run_all();
  return result.failed == 0 ? 0 : 1;
}
