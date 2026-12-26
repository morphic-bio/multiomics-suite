#include "test.hpp"
#include "msa/doubletfinder.hpp"
#include "msa/sparse.hpp"
#include <algorithm>
#include "../../src/doubletfinder_neighbors.hpp"
#include "../../src/loess_local.hpp"
#include <limits>

TEST(doubletfinder_rank_calls_are_stable_and_zero_is_empty) {
  auto calls=msa::doubletfinder_calls({.1,.8,.8,.3},1);
  CHECK(!calls[0]);CHECK(calls[1]);CHECK(!calls[2]);CHECK(!calls[3]);
  calls=msa::doubletfinder_calls({.8,.8},0);CHECK(!calls[0]);CHECK(!calls[1]);
  bool bad=false;try {msa::doubletfinder_calls({.8},2);} catch(const std::exception&) {bad=true;}CHECK(bad);
}
TEST(doubletfinder_degenerate_sweep_and_validation) {
  CHECK(std::isnan(msa::doubletfinder_bimodality(std::vector<double>(30,.2))));
  auto o=msa::DoubletFinderOptions();msa::validate_doubletfinder_options(o);
  CHECK_EQ(o.n_comps,10);CHECK_NEAR(o.pN,.25,0);CHECK_EQ(o.sweep_pN.size(),6);
  CHECK(o.sweep_pK[12]<.1);CHECK(4015*o.sweep_pK[12]<401.5);
  CHECK(o.sweep_pN[2]>.15);
  o.pN=1;bool bad=false;try {msa::validate_doubletfinder_options(o);} catch(const std::exception&) {bad=true;}CHECK(bad);
}

TEST(doubletfinder_fit_and_pca_rules_are_options) {
  // The caller's released rules are the defaults, and the record names the two rules only when set.
  msa::DoubletFinderOptions o;
  CHECK(!o.loess_cut_after_run);CHECK_EQ(o.pca_extra_work,0);CHECK(!o.seurat_sparse_scale);CHECK(!o.seurat_loess_order);
  auto released=msa::doubletfinder_resolved_options(o);
  CHECK(released.find("loess_cut")==nullptr);CHECK(released.find("pca_extra_work")==nullptr);
  o.loess_cut_after_run=true;o.pca_extra_work=7;o.seurat_sparse_scale=true;o.seurat_loess_order=true;msa::validate_doubletfinder_options(o);
  auto r_rules=msa::doubletfinder_resolved_options(o);
  CHECK(r_rules.find("loess_cut")->as_string().find("after a run")!=std::string::npos);
  CHECK_EQ(r_rules.find("pca_extra_work")->as_int(),7);
  CHECK(r_rules.find("scale_arithmetic")->as_string().find("sparse nonzero sums")!=std::string::npos);
  CHECK(r_rules.find("loess_arithmetic")->as_string().find("Initial gene order")!=std::string::npos);
  // A small run returns the annotation clusters behind the share and the variable genes in order;
  // with a given share no clusters are made. The working dimension changes the PCA, not the genes.
  const int n=120,g=60;std::vector<msa::Triplet> t;
  for(int i=0;i<n;++i) for(int j=0;j<g;++j) {
    const int v=((i*7+j*13)%11<4?1:0)+((i<60)==(j<30)?(i+j)%3:0)+(j==0?1:0);
    if(v) t.push_back({i,j,float(v)});
  }
  const auto x=msa::csr_from_triplets(n,g,t);
  msa::DoubletFinderOptions small;small.n_features=30;small.n_comps=4;small.pK=.1;small.seed=5;small.cluster_k=10;
  const auto a=msa::doubletfinder(x,small);
  CHECK_EQ(a.annotations.size(),size_t(n));CHECK_EQ(a.features.size(),size_t(30));
  std::vector<double> sizes(*std::max_element(a.annotations.begin(),a.annotations.end())+1,0.);
  for(int label:a.annotations) sizes[label]+=1;
  double share=0;for(double c:sizes) share+=(c/n)*(c/n);
  CHECK_NEAR(share,a.homotypic_proportion,1e-12);
  auto given=small;given.homotypic_proportion=.2;
  const auto b=msa::doubletfinder(x,given);
  CHECK(b.annotations.empty());CHECK(b.features==a.features);
  auto work=small;work.pca_extra_work=7;
  const auto c=msa::doubletfinder(x,work);
  CHECK(c.features==a.features);CHECK_EQ(c.annotations.size(),size_t(n));
  CHECK_EQ(c.record.find("pca_extra_work")->as_int(),7);CHECK(a.record.find("pca_extra_work")==nullptr);
}
TEST(doubletfinder_nearest_prefix_preserves_distance_and_index_ties) {
  using Entry=std::pair<double,int32_t>;
  const std::vector<Entry> input{{0,8},{4,3},{1,6},{0,0},{1,1},{4,2},{0,4},{1,7},{1,5}};
  const std::vector<Entry> expected{{0,0},{0,4},{0,8},{1,1},{1,5},{1,6},{1,7},{4,2},{4,3}};
  // Include duplicate zero distances: DoubletFinder skips the first sorted
  // point, which need not be the query itself when cell indices break ties.
  for(size_t count=1;count<=input.size();++count) {
    auto found=input;msa::detail::doubletfinder_nearest_prefix(found,count);
    CHECK(std::equal(found.begin(),found.begin()+count,expected.begin()));
  }
  std::vector<Entry> ties;
  for(int i=999;i>=0;--i) ties.emplace_back(i%7,i);
  auto sorted=ties;std::sort(sorted.begin(),sorted.end());
  for(size_t count:{1,2,17,300,1000}) {
    auto found=ties;msa::detail::doubletfinder_nearest_prefix(found,count);
    CHECK(std::equal(found.begin(),found.begin()+count,sorted.begin()));
  }
}

// R 4.5.0 black-box numerical-interface fixtures, Haswell/one thread.
// These straddle the negligible-element boundary; no R source was read.
TEST(doubletfinder_loess_svd_preserves_rounded_stop_boundary) {
  {
    double x[9]={0x1.0000000000000p+0,0x0.0p+0,0x0.0p+0,0x1.101b65c284bb4p-49,0x1.0000000000000p+0,0x0.0p+0,0x0.0p+0,0x0.0p+0,0x0.0p+0};
    const double want[21]={0x1.0000000000000p+0,0x1.0000000000000p+0,0x0.0p+0,-0x1.0000000000000p+0,-0x0.0p+0,-0x0.0p+0,0x0.0p+0,-0x1.0000000000000p+0,0x0.0p+0,0x0.0p+0,0x0.0p+0,0x1.0000000000000p+0,-0x1.0000000000000p+0,-0x0.0p+0,-0x0.0p+0,0x0.0p+0,-0x1.0000000000000p+0,0x0.0p+0,0x0.0p+0,0x0.0p+0,0x1.0000000000000p+0};
    double sigma[3]={},u[9]={},v[9]={};
    const int info=msa::loess_svd_three(x,sigma,u,v);
    CHECK_EQ(info,0);
    for(int j=0;j<3;++j) CHECK_EQ(sigma[j],want[j]);
    for(int j=0;j<9;++j) {CHECK_EQ(u[j],want[3+j]);CHECK_EQ(v[j],want[12+j]);}
  }
  {
    double x[9]={0x1.0000000000000p+0,0x0.0p+0,0x0.0p+0,0x1.203af9ee74e4fp-49,0x1.0000000000000p+0,0x0.0p+0,0x0.0p+0,0x0.0p+0,0x0.0p+0};
    const double want[21]={0x1.0000000000005p+0,0x1.ffffffffffff8p-1,0x0.0p+0,-0x1.6a09e667f3bd0p-1,-0x1.6a09e667f3bc9p-1,0x0.0p+0,0x1.6a09e667f3bc9p-1,-0x1.6a09e667f3bd0p-1,0x0.0p+0,0x0.0p+0,0x0.0p+0,0x1.0000000000000p+0,-0x1.6a09e667f3bcap-1,-0x1.6a09e667f3bd0p-1,0x0.0p+0,0x1.6a09e667f3bd0p-1,-0x1.6a09e667f3bcap-1,0x0.0p+0,0x0.0p+0,0x0.0p+0,0x1.0000000000000p+0};
    double sigma[3]={},u[9]={},v[9]={};
    const int info=msa::loess_svd_three(x,sigma,u,v);
    CHECK_EQ(info,0);
    for(int j=0;j<3;++j) CHECK_EQ(sigma[j],want[j]);
    for(int j=0;j<9;++j) {CHECK_EQ(u[j],want[3+j]);CHECK_EQ(v[j],want[12+j]);}
  }
}
