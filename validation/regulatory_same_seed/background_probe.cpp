#include "msa/regulatory.hpp"
#include "msa/common.hpp"
#include <iostream>
#include <iomanip>
int main() {
  uint64_t seed;int np,nc,nm;
  while(std::cin>>seed>>np>>nc>>nm) {
    std::vector<msa::Triplet> values,matches;std::vector<double>gc(np);
    for(int p=0;p<np;++p)for(int c=0;c<nc;++c){float v;std::cin>>v;if(v)values.push_back({c,p,v});}
    for(auto&g:gc)std::cin>>g;
    for(int p=0;p<np;++p)for(int m=0;m<nm;++m){int v;std::cin>>v;if(v)matches.push_back({p,m,float(v)});}
    auto counts=msa::csr_from_triplets(nc,np,std::move(values));auto hits=msa::csr_from_triplets(np,nm,std::move(matches));
    msa::BackgroundOptions options;options.draw="chromvar";options.seed=seed;
    auto back=msa::background_peaks(counts,gc,options);auto result=msa::chromvar(counts,hits,back,1);
    for(int p=0;p<np;++p)for(int t=0;t<back.cols;++t)std::cout<<int(back.at(p,t))<<' ';std::cout<<'\n'<<std::setprecision(17);
    for(auto v:result.deviations.values)std::cout<<v<<' ';std::cout<<'\n';
    for(auto v:result.z.values)std::cout<<v<<' ';std::cout<<'\n';
  }
}
