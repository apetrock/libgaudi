#include "gaudi/duchamp/lie_contact_lift_demo.hpp"
#include "gaudi/vermeer/vermeer.hpp"

int main() {
  return gaudi::vermeer::vermeer(
      gaudi::duchamp::lie_contact_lift_demo_adapter::create());
}
