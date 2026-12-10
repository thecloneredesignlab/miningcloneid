// Check the native doubling and ordinary-division transitions at literal zero.
#include "culture_kernel.cpp"
#include <cassert>
#include <iostream>

int main() {
  double p[NC] = {1.5, 0.003, 0.012, 0.00001, 0.0, 0.8, 1.2,
                  3.5, 0.5, 1.8, 0.005, 1.2, 2.5, 3.0};
  const auto zero = build(0., p);
  p[4] = 0.001;
  const auto positive = build(0., p);
  for (int j : {0, 22, 54}) {
    const int doubling = 2 * (j + 22) - 22;
    assert(zero.g[j][1].to == doubling && zero.g[j][1].v == 0.0);
    assert(positive.g[j][1].to == doubling && positive.g[j][1].v > 0.0);
    assert(zero.g[j][0].v == positive.g[j][0].v);
    assert(zero.g[j][2].v > 0.0);
    assert(std::abs(positive.g[j][2].v / zero.g[j][2].v - (1 - p[4])) < 1e-14);
  }
  assert(zero.g[66][1].to == 66 && positive.g[66][1].to == 66);
  std::cout << "check\tstatus\nexact_zero_transition_and_ordinary_division\tpassed\n";
}
