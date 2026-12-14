#include "gaudi/test/asawa_spatial_tests.hpp"
#include "gaudi/test/rod_dynamic_tests.hpp"
#include "gaudi/test/shell_dynamic_tests.hpp"
#include "gaudi/test/test.hpp"

int main() {
  auto result = gaudi::test::Registry::run_all();
  return result.failed == 0 ? 0 : 1;
}
