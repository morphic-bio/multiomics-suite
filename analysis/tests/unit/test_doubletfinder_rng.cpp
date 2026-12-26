#include "test.hpp"
#include "msa/doubletfinder_rng.hpp"

// Expected values exported through public R 4.5.0 APIs, with
// RNGkind("Mersenne-Twister", "Inversion", "Rejection").
TEST(doubletfinder_R_stream_seed_0) {
  msa::DoubletFinderRng uniform(0);
  const double u[]={0.8966972001362592,0.26550866314209998,0.37212389963679016,0.57285336335189641,0.90820778999477625,0.2016819310374558,0.89838968496769667,0.94467526860535145};
  for(double x:u) CHECK_EQ(uniform.uniform(),x);
  msa::DoubletFinderRng normal(0);
  const double z[]={1.2629542848807933,-0.3262333607056494,1.3297992629225006,1.2724293214294047,0.41464143445640822,-1.5399500419037095,-0.92856703471353808,-0.2947204467905602};
  for(double x:z) CHECK_NEAR(normal.normal(),x,3e-15);
  {
    msa::DoubletFinderRng integer(0);
    const uint64_t expected[]={0u,0u,0u,0u,0u,0u,0u,0u};
    for(auto x:expected) CHECK_EQ(integer.below(1u),x);
  }
  {
    msa::DoubletFinderRng integer(0);
    const uint64_t expected[]={1u,0u,1u,0u,0u,1u,0u,0u};
    for(auto x:expected) CHECK_EQ(integer.below(2u),x);
  }
  {
    msa::DoubletFinderRng integer(0);
    const uint64_t expected[]={13u,3u,6u,0u,1u,10u,13u,0u};
    for(auto x:expected) CHECK_EQ(integer.below(17u),x);
  }
  {
    msa::DoubletFinderRng integer(0);
    const uint64_t expected[]={323u,166u,128u,298u,269u,186u,306u,84u};
    for(auto x:expected) CHECK_EQ(integer.below(384u),x);
  }
  {
    msa::DoubletFinderRng integer(0);
    const uint64_t expected[]={17400u,37542u,13217u,61910u,41229u,13498u,45024u,50452u};
    for(auto x:expected) CHECK_EQ(integer.below(65536u),x);
  }
  {
    msa::DoubletFinderRng integer(0);
    const uint64_t expected[]={13217u,61910u,41229u,45024u,50452u,61256u,42708u,17512u};
    for(auto x:expected) CHECK_EQ(integer.below(65537u),x);
  }
  {
    msa::DoubletFinderRng integer(0);
    const uint64_t expected[]={1703756792u,1598263974u,1753232289u,1711075798u,690659597u,265368762u,758296544u,1649722644u};
    for(auto x:expected) CHECK_EQ(integer.below(2147483647u),x);
  }
  msa::DoubletFinderRng subset(0);
  CHECK(subset.sample_without_replacement(384,8)==std::vector<int64_t>({323,166,128,298,269,186,306,84}));
  msa::DoubletFinderRng after(0);
  for(int i=0;i<1999;++i) after.normal();
  const uint64_t expected[]={8217u,8357u,311u,1788u,8597u,1530u,453u,1398u};
  for(auto x:expected) CHECK_EQ(after.below(10000),x);
}
TEST(doubletfinder_R_stream_seed_42) {
  msa::DoubletFinderRng uniform(42);
  const double u[]={0.91480604349635541,0.93707541329786181,0.28613953478634357,0.83044762606732547,0.64174551889300346,0.51909594913013279,0.73658831464126706,0.13466659723781049};
  for(double x:u) CHECK_EQ(uniform.uniform(),x);
  msa::DoubletFinderRng normal(42);
  const double z[]={1.3709584471466685,-0.56469817139608869,0.3631284113373392,0.63286260496104041,0.40426832314099903,-0.10612451609148403,1.5115219974389389,-0.094659038413097557};
  for(double x:z) CHECK_NEAR(normal.normal(),x,3e-15);
  {
    msa::DoubletFinderRng integer(42);
    const uint64_t expected[]={0u,0u,0u,0u,0u,0u,0u,0u};
    for(auto x:expected) CHECK_EQ(integer.below(1u),x);
  }
  {
    msa::DoubletFinderRng integer(42);
    const uint64_t expected[]={0u,0u,0u,0u,1u,1u,1u,1u};
    for(auto x:expected) CHECK_EQ(integer.below(2u),x);
  }
  {
    msa::DoubletFinderRng integer(42);
    const uint64_t expected[]={16u,4u,0u,9u,3u,16u,14u,6u};
    for(auto x:expected) CHECK_EQ(integer.below(17u),x);
  }
  {
    msa::DoubletFinderRng integer(42);
    const uint64_t expected[]={48u,320u,152u,73u,227u,145u,121u,48u};
    for(auto x:expected) CHECK_EQ(integer.below(384u),x);
  }
  {
    msa::DoubletFinderRng integer(42);
    const uint64_t expected[]={61412u,54424u,34019u,8825u,46207u,47127u,16739u,61604u};
    for(auto x:expected) CHECK_EQ(integer.below(65536u),x);
  }
  {
    msa::DoubletFinderRng integer(42);
    const uint64_t expected[]={61412u,54424u,46207u,47127u,16739u,61604u,9090u,62040u};
    for(auto x:expected) CHECK_EQ(integer.below(65537u),x);
  }
  {
    msa::DoubletFinderRng integer(42);
    const uint64_t expected[]={1781592036u,1228985496u,608797923u,1016144505u,674280575u,1965996055u,1866875235u,1985540260u};
    for(auto x:expected) CHECK_EQ(integer.below(2147483647u),x);
  }
  msa::DoubletFinderRng subset(42);
  CHECK(subset.sample_without_replacement(384,8)==std::vector<int64_t>({48,320,152,73,227,145,121,383}));
  msa::DoubletFinderRng after(42);
  for(int i=0;i<1999;++i) after.normal();
  const uint64_t expected[]={4513u,6828u,6483u,9210u,6738u,2771u,1467u,2101u};
  for(auto x:expected) CHECK_EQ(after.below(10000),x);
}
TEST(doubletfinder_R_stream_seed_2147483647) {
  msa::DoubletFinderRng uniform(2147483647);
  const double u[]={0.68966742674820125,0.98787517822347581,0.19676422467455268,0.9124525545630604,0.94435107288882136,0.27110696816816926,0.5924680836033076,0.074922924628481269};
  for(double x:u) CHECK_EQ(uniform.uniform(),x);
  msa::DoubletFinderRng normal(2147483647);
  const double z[]={0.49490790107688132,-0.85323596952647529,1.5923866380039915,0.23389842872984717,0.40860004859249394,-1.9078704178200177,0.084875097332110627,0.063789713352606844};
  for(double x:z) CHECK_NEAR(normal.normal(),x,3e-15);
  {
    msa::DoubletFinderRng integer(2147483647);
    const uint64_t expected[]={0u,0u,0u,0u,0u,0u,0u,0u};
    for(auto x:expected) CHECK_EQ(integer.below(1u),x);
  }
  {
    msa::DoubletFinderRng integer(2147483647);
    const uint64_t expected[]={0u,1u,1u,0u,0u,1u,1u,0u};
    for(auto x:expected) CHECK_EQ(integer.below(2u),x);
  }
  {
    msa::DoubletFinderRng integer(2147483647);
    const uint64_t expected[]={14u,5u,0u,7u,11u,14u,8u,12u};
    for(auto x:expected) CHECK_EQ(integer.below(17u),x);
  }
  {
    msa::DoubletFinderRng integer(2147483647);
    const uint64_t expected[]={142u,229u,95u,359u,302u,152u,360u,312u};
    for(auto x:expected) CHECK_EQ(integer.below(384u),x);
  }
  {
    msa::DoubletFinderRng integer(2147483647);
    const uint64_t expected[]={64741u,59798u,17767u,4910u,64360u,36492u,17720u,16047u};
    for(auto x:expected) CHECK_EQ(integer.below(65536u),x);
  }
  {
    msa::DoubletFinderRng integer(2147483647);
    const uint64_t expected[]={64741u,17767u,64360u,36492u,17720u,16047u,2268u,42274u};
    for(auto x:expected) CHECK_EQ(integer.below(65537u),x);
  }
  {
    msa::DoubletFinderRng integer(2147483647);
    const uint64_t expected[]={814677221u,845146518u,1908426087u,397087534u,681114472u,121147020u,145245496u,109199023u};
    for(auto x:expected) CHECK_EQ(integer.below(2147483647u),x);
  }
  msa::DoubletFinderRng subset(2147483647);
  CHECK(subset.sample_without_replacement(384,8)==std::vector<int64_t>({142,229,95,359,302,152,360,312}));
  msa::DoubletFinderRng after(2147483647);
  for(int i=0;i<1999;++i) after.normal();
  const uint64_t expected[]={5007u,2404u,517u,6036u,8730u,1769u,9362u,3597u};
  for(auto x:expected) CHECK_EQ(after.below(10000),x);
}
TEST(doubletfinder_R_stream_invalid_arguments) {
  bool bad=false;try {msa::DoubletFinderRng rng(2147483648u);} catch(const std::exception&) {bad=true;}CHECK(bad);
  msa::DoubletFinderRng rng(0);
  bad=false;try {rng.below(0);} catch(const std::exception&) {bad=true;}CHECK(bad);
  bad=false;try {rng.sample_without_replacement(3,4);} catch(const std::exception&) {bad=true;}CHECK(bad);
}
