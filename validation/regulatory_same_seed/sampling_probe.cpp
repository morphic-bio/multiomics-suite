#include "msa/regulatory_rng.hpp"
#include "msa/common.hpp"
#include <iostream>
#include <iomanip>
namespace msa { [[noreturn]] void fail(const std::string& s) { throw Error(s); } }
int main() {
  uint64_t seed;int n,size;
  while(std::cin>>seed>>n>>size) {
    std::vector<double> p(n);for(auto& x:p) std::cin>>x;
    msa::DoubletFinderRng rng(seed);
    auto out=msa::r_weighted_sample_without_replacement(rng,p,size);
    for(auto x:out) std::cout<<x<<' ';
    std::cout<<std::setprecision(17);
    for(int i=0;i<4;++i) std::cout<<rng.uniform()<<' ';
    std::cout<<'\n';
  }
}
