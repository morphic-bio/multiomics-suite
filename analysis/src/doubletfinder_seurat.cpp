// Seurat 5.3.0's MIT Louvain implementation, used only for DoubletFinder's
// homotypic annotations. Existing suite clustering paths are unchanged.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include "msa/seurat_louvain.hpp"
#include "msa/graph.hpp"
#include "msa/common.hpp"
#include "msa/doubletfinder_rng.hpp"
#include <map>

namespace msa {
std::vector<int32_t> doubletfinder_annotations(const DenseMatrix& pcs,int k,double resolution,
    uint64_t seed,int threads,int starts,int iterations,bool annoy) {
  // annoy: the search of Seurat's FindNeighbors at its defaults (50 trees, Annoy's default search size).
  auto nn=knn(pcs,std::min<int64_t>(k-1,pcs.rows-1),annoy?KnnMethod::Annoy:KnnMethod::Exact,threads);
  auto graph=snn_graph(nn,1./15);const int actual_k=nn.k+1;
  std::vector<int> a,b;std::vector<double> weights;
  // Recover the exact rational Jaccard from its stored float. Integer shared
  // counts are unambiguous at this k. Iteration order equals the R CSC lower triangle.
  auto weight=[&](float w) {double shared=std::round(double(w)*2*actual_k/(1+double(w)));return shared/(2*actual_k-shared);};
  for(int i=0;i<graph.n_rows;++i) for(int64_t p=graph.indptr[i];p<graph.indptr[i+1];++p)
    if(i<graph.indices[p]) {a.push_back(i);b.push_back(graph.indices[p]);weights.push_back(weight(graph.data[p]));}
  if(a.empty()) fail("DoubletFinder annotation SNN has no network edges");
  auto ids=seurat_louvain_edges(static_cast<int>(graph.n_rows),a,b,weights,resolution,seed,starts,iterations).labels;
  std::map<int32_t,int> sizes;std::vector<int32_t> order;
  for(int l:ids) {if(!sizes.count(l)) order.push_back(l);++sizes[l];}
  std::vector<int32_t> singletons,groups;
  for(int l:order) (sizes[l]==1?singletons:groups).push_back(l);
  if(groups.empty()) return ids;
  for(int label:singletons) {
    auto cell=std::find(ids.begin(),ids.end(),label)-ids.begin();
    std::map<int32_t,double> sums;
    for(int64_t p=graph.indptr[cell];p<graph.indptr[cell+1];++p) sums[ids[graph.indices[p]]]+=weight(graph.data[p]);
    double maximum=-1;std::vector<int32_t> choices;
    for(int group:groups) {
      const double v=sums[group]/sizes[group];
      if(v>maximum) {maximum=v;choices.clear();}
      if(v==maximum) choices.push_back(group);
    }
    // The reference resets to its chain seed before each singleton assignment.
    DoubletFinderRng choice(seed);const auto selected=choices[choice.below(choices.size())];
    ids[cell]=selected;++sizes[selected];sizes[label]=0;
  }
  return ids;
}
} // namespace msa
