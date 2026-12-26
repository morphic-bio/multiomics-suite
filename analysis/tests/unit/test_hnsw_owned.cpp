#include "test.hpp"
#include "../../src/hierarchical_neighbors.hpp"
using namespace msa;
TEST(hnsw_owned_retains_query_ties_and_workspace_reuse) {
  const float points[] = {0,0, 1,0, 3,0, 5,0, 7,0};
  hierarchical_neighbors::Index index(points,5,2);
  for(int i=0;i<5;++i)index.add();
  auto workspace=index.query_state();
  for(int repeat=0;repeat<3;++repeat){
    auto result=index.search(points+4,3,workspace);
    CHECK_EQ(result.size(),3);
    CHECK_EQ(result.top().second,3);CHECK_EQ(result.top().first,4.f);result.pop();
    CHECK_EQ(result.top().second,1);CHECK_EQ(result.top().first,4.f);result.pop();
    CHECK_EQ(result.top().second,2);CHECK_EQ(result.top().first,0.f);
  }
}
TEST(hnsw_owned_keeps_the_simd_residual_dimensions) {
  float a[17],b[17]={};for(int i=0;i<17;++i)a[i]=i+.125f;
  CHECK_EQ(hierarchical_neighbors::squared_distance(a,b,17),1530.265625f);
}
