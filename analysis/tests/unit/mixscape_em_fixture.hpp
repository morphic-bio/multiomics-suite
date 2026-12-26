// The two-component fit of Seurat's RunMixscape on constructed projections, as mixtools::normalmixEM returns it
// after set.seed(1) with no mixing proportions given. Written by
// validation/mixscape_compat/export_mixtools_reference.R, which states the formulas of the values.
// mixtools 2.0.0, R version 4.5.0 (2025-04-11)
#pragma once

namespace mixscape_em_fixture {
const double start_weight_perturbed = 0.58360240890933046;  // u2 / (u1 + u2) of runif(2) after set.seed(1)
struct Fit {
  const char* data;
  int max_iterations;
  bool converged;
  int iterations;
  double weight, mu, sd, loglik;  // of the perturbed component; the log-likelihood of the fit returned
  double first_logliks[3];
};
const Fit fits[] = {
    {"separated", 60, false, 60, 0.28790731772167399, 1.1101675613831943, 1.1044824756529215, -418.21315350095369, {-428.06843210481162, -419.19406990861989, -419.00718240569068}},
    {"separated", 5000, true, 164, 0.19381029158791838, 1.5819712584590719, 0.89505748125031581, -417.7779196476464, {-428.06843210481162, -419.19406990861989, -419.00718240569068}},
    {"near_null", 60, false, 60, 0.62517836621744294, 0.081873327943318752, 0.82334522032038682, -345.95469626134661, {-349.65186352385177, -346.33738257365559, -346.05308562348011}},
    {"near_null", 5000, true, 3273, 0.9999941583607832, 0.055466165255876991, 0.83182075299662839, -345.74410247927904, {-349.65186352385177, -346.33738257365559, -346.05308562348011}},
};
}  // namespace mixscape_em_fixture
