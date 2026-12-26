#include "msa/regulatory_rng.hpp"
#include "msa/common.hpp"
#include <algorithm>
#include <cmath>
#include <deque>
#include <numeric>

namespace msa {
namespace {
// A value-only min-heap supplies descending weights. Equal children choose
// the left child, and an equal parent stays put. The resulting tie order is
// checked against sample.int(prob=...) through its public interface.
void descending_weights(std::vector<double>& p, std::vector<int64_t>& index) {
  auto sift = [&](size_t root, size_t end) {
    const double value=p[root]; const int64_t id=index[root];
    for(size_t child=root*2+1; child<end; child=root*2+1) {
      if(child+1<end && p[child]>p[child+1]) ++child;
      if(value<=p[child]) break;
      p[root]=p[child];index[root]=index[child];root=child;
    }
    p[root]=value;index[root]=id;
  };
  for(size_t root=p.size()/2;root>0;--root) sift(root-1,p.size());
  for(size_t end=p.size();end>1;--end) {
    std::swap(p[0],p[end-1]);std::swap(index[0],index[end-1]);sift(0,end-1);
  }
}
}
std::vector<int64_t> weighted_sample_without_replacement(
    const std::function<double()>& uniform,const std::vector<double>& weights,int64_t size) {
  double sum=0;int64_t positive=0;
  for(double w:weights) {
    if(!std::isfinite(w)||w<0) fail("weighted sample requires finite nonnegative weights");
    sum+=w;positive+=w>0;
  }
  if(size<0 || size>positive || !(sum>0) || !std::isfinite(sum))
    fail("insufficient positive weights for sampling without replacement");
  std::vector<double> p=weights;for(double& v:p) v/=sum;
  std::vector<int64_t> index(p.size()),out;std::iota(index.begin(),index.end(),0);
  descending_weights(p,index);out.reserve(size);
  double remaining=1;
  for(int64_t draw=0;draw<size;++draw) {
    const double target=uniform()*remaining;
    double cumulative=0;size_t chosen=0,limit=p.size()-draw;
    for(;chosen+1<limit;++chosen) { cumulative+=p[chosen];if(target<=cumulative) break; }
    out.push_back(index[chosen]);remaining-=p[chosen];
    for(size_t j=chosen;j+1<limit;++j) {p[j]=p[j+1];index[j]=index[j+1];}
  }
  return out;
}
std::vector<int64_t> r_weighted_sample_without_replacement(
    DoubletFinderRng& rng,const std::vector<double>& weights,int64_t size) {
  return weighted_sample_without_replacement([&]{return rng.uniform();},weights,size);
}
ChromvarAliasSampler::ChromvarAliasSampler(const std::vector<double>& weights)
    : probability_(weights),alias_(weights.size()) {
  double sums[2]={0,0};size_t position=0;
  for(double p:weights) {
    if(!std::isfinite(p) || p<0) fail("invalid chromVAR sampling weight");
    sums[position++%2]+=p;
  }
  const double sum=sums[0]+sums[1];
  if(!(sum>0) || !std::isfinite(sum)) fail("empty chromVAR sampling population");
  std::deque<int64_t> small;
  std::vector<int64_t> large;
  for(size_t i=0;i<weights.size();++i) {
    probability_[i]=weights[i]*weights.size()/sum;alias_[i]=i;
    if(probability_[i]>=1) large.push_back(i);
  }
  for(size_t i=weights.size();i>0;--i)
    if(probability_[i-1]<1) small.push_back(i-1);
  while(!small.empty() && !large.empty()) {
    const auto lo=small.back(),hi=large.back();small.pop_back();alias_[lo]=hi;
    probability_[hi]-=1-probability_[lo];
    if(probability_[hi]<1) {large.pop_back();small.push_front(hi);}
  }
}
int64_t ChromvarAliasSampler::draw(DoubletFinderRng& rng) const {
  const double value=rng.uniform()*probability_.size();
  const auto index=static_cast<size_t>(value);
  return value-index<probability_[index] ? index : alias_[index];
}
}  // namespace msa
