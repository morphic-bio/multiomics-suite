#include "msa/regulatory_rng.hpp"
#include <iomanip>
#include <iostream>
int main() {
  double query, value;
  std::cout << std::setprecision(17);
  while (std::cin >> query >> value)
    std::cout << msa::signac_singleton_density_weight(query, value) << '\n';
}
