#include "test.hpp"
#include "../../src/umap_graph.hpp"
#include <limits>
using namespace msa;
TEST(umap_curve_retains_frozen_package_fit) {
  const auto curve = layout::curve_parameters(1., .5);
  CHECK_EQ(curve.first, 0x1.2a7b88fae7566p-1);
  CHECK_EQ(curve.second, 0x1.559232215203cp+0);
}
TEST(umap_weights_retain_frozen_zero_and_fractional_distances) {
  layout::Neighbors neighbors(5);
  neighbors[0] = {{1,0}, {2,.2}, {3,1.2}, {4,3.2}};
  layout::similarities(neighbors, layout::SimilarityOptions());
  CHECK_EQ(neighbors[0][0].second, 1.);
  CHECK_EQ(neighbors[0][1].second, 1.);
  CHECK_EQ(neighbors[0][2].second, 0x1.2f19420c11f4fp-2);
  CHECK_EQ(neighbors[0][3].second, 0x1.a8e2be97c6817p-6);
  double a[2] = {0,0}, b[2] = {1e-30,0};
  CHECK_EQ(layout::squared_distance(a,b,2), std::numeric_limits<double>::epsilon());
}
