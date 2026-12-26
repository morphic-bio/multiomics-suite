#include "test.hpp"
#include "msa/scrublet_compat.hpp"
#include <limits>

TEST(scrublet_compat_defaults_and_errors) {
  const auto o=msa::scrublet_package_defaults();
  CHECK_EQ(o.gene_selection,"vscore");CHECK_EQ(o.gene_filter,"normalized");
  CHECK_EQ(o.score.threshold,"minimum");CHECK_EQ(o.threshold_fallback,"none");
  CHECK_EQ(o.variance_ddof,0);CHECK_EQ(o.neighbor_rounding,"half-even");
  CHECK_EQ(o.simulation_rounding,"floor");CHECK_NEAR(o.score.expected_doublet_rate,.1,0);
  CHECK_NEAR(msa::scrublet_score_error(11,30,.1,2,.02),.013195642674014579,1e-16);
  CHECK(msa::scrublet_score_error(11,30,.1,2,.04)>msa::scrublet_score_error(11,30,.1,2,.02));
  auto invalid=o;invalid.umi_subsampling=1.1;bool threw=false;
  try {msa::validate_scrublet_options(invalid);} catch (const std::exception&) {threw=true;}
  CHECK(threw);
}
TEST(scrublet_threshold_failure_has_no_fallback) {
  CHECK(std::isnan(msa::threshold_minimum_scrublet({})));
  CHECK(std::isnan(msa::threshold_minimum_scrublet(std::vector<double>(100,.2))));
  CHECK(std::isnan(msa::threshold_minimum_scrublet({.1,std::numeric_limits<double>::quiet_NaN()})));
  std::vector<double> two_modes{0,1};
  two_modes.insert(two_modes.end(),100,.2);two_modes.insert(two_modes.end(),100,.8);
  CHECK_NEAR(msa::threshold_minimum_scrublet(two_modes),.498046875,0);
}
