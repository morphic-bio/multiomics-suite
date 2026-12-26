#include "msa/doublets_iterative.hpp"
#include "msa/common.hpp"
#include "test.hpp"
#include <cmath>

TEST(iterative_threshold_objective) {
  std::vector<double> observed{.01,.02,.03,.04,.05,.06,.07,.08,.85,.95};
  std::vector<double> artificial{.7,.8,.9,.99};
  auto t=msa::doublet_threshold(observed,artificial,.2,.05,1);
  CHECK_NEAR(t.called_fraction,.2,1e-12);
  CHECK_NEAR(t.false_negative,0,1e-12);
  CHECK_NEAR(t.false_positive,.2,1e-12);
  CHECK_NEAR(t.objective,.2,1e-12);
  CHECK_NEAR(t.relative_deviation,0,1e-12);
  CHECK_NEAR(t.expected_low,.15,1e-12);
  bool failed=false;
  try { msa::doublet_threshold(observed,artificial,-1,.05,1); } catch(const msa::Error&) { failed=true; }
  CHECK(failed);
}

TEST(iterative_threshold_uses_remaining_training_negatives) {
  std::vector<double> observed{.01,.02,.03,.04,.05,.06,.07,.08,.85,.95};
  std::vector<double> artificial{.7,.8,.9,.99};
  std::vector<bool> training(10,true);training[8]=training[9]=false;
  auto t=msa::doublet_threshold(observed,artificial,.2,.05,1,training);
  CHECK_NEAR(t.called_fraction,.2,1e-12); // all cells still count toward loading.
  CHECK_NEAR(t.false_positive,0,1e-12);  // previously excluded candidates are not false positives.
  CHECK_NEAR(t.objective,0,1e-12);
  CHECK(t.n_training_real==8);
  for(const auto& invalid:{std::vector<bool>(9,true),std::vector<bool>(10,false)}) {
    bool failed=false;
    try {msa::doublet_threshold(observed,artificial,.2,.05,1,invalid);}catch(const msa::Error&){failed=true;}
    CHECK(failed);
  }
}

TEST(iterative_bootstrap_uses_real_coexpression_distribution) {
  std::vector<double> density{.1,.2,.3,.4,.8,.9},coexpression{0,1,1,2,1.5,3};
  auto scores=msa::doublet_bootstrap_scores(density,coexpression,4);
  std::vector<double> expected{.175,.475,.525,.7,.775,.95};
  for(size_t i=0;i<scores.size();++i)CHECK_NEAR(scores[i],expected[i],1e-12);
  coexpression[4]=100;coexpression[5]=101;
  auto changed=msa::doublet_bootstrap_scores(density,coexpression,4);
  for(int i=0;i<4;++i)CHECK_NEAR(scores[i],changed[i],0);
  auto constant=msa::doublet_bootstrap_scores(density,{0,0,0,0,1,2},4);
  for(size_t i=0;i<density.size();++i)CHECK_NEAR(constant[i],density[i],0);
}
