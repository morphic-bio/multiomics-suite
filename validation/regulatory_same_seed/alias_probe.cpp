#include "msa/regulatory_rng.hpp"
#include "msa/common.hpp"
#include <iostream>
#include <iomanip>
namespace msa { [[noreturn]] void fail(const std::string& s) { throw Error(s); } }
int main() {
  uint64_t seed;int n,bins,iters;
  while(std::cin>>seed>>n>>bins>>iters) {
    std::vector<int> member(n),density(bins);std::vector<double> p(bins*bins);
    for(auto& x:member)std::cin>>x;for(auto& x:density)std::cin>>x;for(auto& x:p)std::cin>>x;
    msa::DoubletFinderRng rng(seed);std::vector<int64_t> result(n*iters);std::vector<double>w(n);
    for(int b=0;b<bins;++b) {
      if(!density[b])continue;
      for(int i=0;i<n;++i)w[i]=p[b*bins+member[i]]/density[member[i]];
      msa::ChromvarAliasSampler sampler(w);
      for(int i=0;i<n;++i)if(member[i]==b) for(int t=0;t<iters;++t)result[i*iters+t]=sampler.draw(rng);
    }
    for(auto x:result)std::cout<<x<<' ';std::cout<<std::setprecision(17);
    for(int i=0;i<4;++i)std::cout<<rng.uniform()<<' ';std::cout<<'\n';
  }
}
