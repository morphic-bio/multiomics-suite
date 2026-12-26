// chromVAR's MIT procedure; the alias sampler was checked through its package
// interface. Covariance/Cholesky use the suite-owned numerical routines.
#include "msa/regulatory.hpp"
#include "msa/regulatory_rng.hpp"
#include "msa/common.hpp"
#include "msa/numerics.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <limits>

namespace msa {
DenseMatrix chromvar_background_peaks(const CsrMatrix& counts,const std::vector<double>& gc,
                                     const BackgroundOptions& o) {
  counts.validate("chromVAR counts");
  if(o.seed>2147483647u)fail("R-compatible seed must be in [0, 2147483647]");
  if(gc.size()!=counts.n_cols || o.iterations<2 || o.bins<2 || o.bins>200 ||
     !(o.width>0) || !std::isfinite(o.width)) fail("invalid chromVAR background options");
  for(float value:counts.data)
    if(!std::isfinite(value)||value<0) fail("backgrounds require finite nonnegative counts");
  const auto sums=col_sums(counts);const int64_t n=sums.size();
  if(n<3) fail("chromVAR requires at least three accessible peaks");
  DenseMatrix x(n,2);
  for(int64_t i=0;i<n;++i) {
    if(!(sums[i]>0)) fail("chromVAR background draw requires every peak to have at least one count");
    if(!std::isfinite(gc[i])||gc[i]<0||gc[i]>1) fail("invalid GC bias");
    x.at(i,0)=std::log10(sums[i]);x.at(i,1)=gc[i];
  }
  const auto transformed=numerics::whiten_two_columns(x,0);
  std::vector<double> lo(2,std::numeric_limits<double>::infinity()), hi(2,-std::numeric_limits<double>::infinity());
  for(int64_t i=0;i<n;++i) for(int j=0;j<2;++j) {
    lo[j]=std::min(lo[j],transformed.at(i,j));hi[j]=std::max(hi[j],transformed.at(i,j));
  }
  const std::vector<double> span{hi[0]-lo[0],hi[1]-lo[1]};
  if(!(span[0]>0 && span[1]>0)) fail("chromVAR background has a constant bias dimension");
  const int nbins=o.bins*o.bins;
  std::vector<std::vector<int64_t>> members(nbins);
  std::vector<int> membership(n);
  for(int64_t i=0;i<n;++i) {
    const int a=std::clamp(int(std::round((transformed.at(i,0)-lo[0])/span[0]*(o.bins-1))),0,o.bins-1);
    const int b=std::clamp(int(std::round((transformed.at(i,1)-lo[1])/span[1]*(o.bins-1))),0,o.bins-1);
    membership[i]=a*o.bins+b;members[membership[i]].push_back(i);
  }
  DenseMatrix result(n,o.iterations);DoubletFinderRng rng(o.seed);
  std::vector<double> weights(n),bin_weights(nbins);
  for(int from=0;from<nbins;++from) {
    if(members[from].empty()) continue;
    for(int to=0;to<nbins;++to) {
      const double dx=(from/o.bins-to/o.bins)*span[0]/(o.bins-1);
      const double dy=(from%o.bins-to%o.bins)*span[1]/(o.bins-1);
      bin_weights[to]=members[to].empty() ? 0 :
          std::exp(-(dx*dx+dy*dy)/(2*o.width*o.width))/members[to].size();
    }
    for(int64_t i=0;i<n;++i) weights[i]=bin_weights[membership[i]];
    const ChromvarAliasSampler sampler(weights);
    for(auto peak:members[from])
      for(int iteration=0;iteration<o.iterations;++iteration)
        result.at(peak,iteration)=sampler.draw(rng);
  }
  return result;
}
}  // namespace msa
