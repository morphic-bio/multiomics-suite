#include "msa/doubletfinder_rng.hpp"
#include "msa/common.hpp"
#include <boost/math/distributions/normal.hpp>
#include <cmath>
#include <numeric>
#include <sstream>
#include <unordered_set>

namespace msa {
DoubletFinderRng::DoubletFinderRng(uint64_t seed) {
  if(seed>2147483647u) fail("DoubletFinder R-compatible seed must be in [0, 2147483647]");
  // Infer initialization from public .Random.seed exports; standard-library
  // MT19937 supplies the recurrence. No R source is incorporated.
  uint32_t state=static_cast<uint32_t>(seed);
  for(int i=0;i<51;++i) state=69069u*state+1u;
  std::ostringstream serialized;
  for(int i=0;i<624;++i) {state=69069u*state+1u;serialized<<state<<' ';}
  serialized<<624;
  std::istringstream input(serialized.str());input>>engine_;
  if(!input) fail("could not initialize DoubletFinder MT19937 state");
}
double DoubletFinderRng::uniform() {
  const double u=static_cast<double>(engine_())*0x1p-32;
  // Uniform draws are strictly inside (0, 1), including the zero-word case.
  return u==0?0.5/4294967295.:u;
}
uint64_t DoubletFinderRng::below(uint64_t bound) {
  if(bound==0 || bound>2147483647u) fail("DoubletFinder sample population outside supported integer range");
  int bits=0;for(uint64_t v=bound-1;v;v>>=1) ++bits;
  const uint64_t mask=(uint64_t(1)<<bits)-1;
  for(;;) {
    uint64_t candidate=0;
    // Preserve consumption at powers of two, including a singleton sample.
    for(int used=0;used<=bits;used+=16)
      candidate=(candidate<<16)+static_cast<uint64_t>(std::floor(uniform()*65536.));
    candidate&=mask;if(candidate<bound) return candidate;
  }
}
double DoubletFinderRng::normal() {
  const double first=uniform(),second=uniform();
  const double probability=(std::floor(first*134217728.)+second)/134217728.;
  return boost::math::quantile(boost::math::normal_distribution<double>(),probability);
}
std::vector<int64_t> DoubletFinderRng::sample_without_replacement(int64_t population,int64_t size) {
  if(population<0 || population>2147483647 || size<0 || size>population)
    fail("invalid DoubletFinder sample without replacement");
  if(population>10000000 && size<=population/2) {
    std::unordered_set<int64_t> seen;std::vector<int64_t> result;result.reserve(size);
    while(result.size()<static_cast<size_t>(size)) {
      const int64_t selected=below(population);
      if(seen.insert(selected).second) result.push_back(selected);
    }
    return result;
  }
  std::vector<int64_t> pool(population),result;std::iota(pool.begin(),pool.end(),0);result.reserve(size);
  for(int64_t i=0;i<size;++i) {
    const int64_t selected=below(population-i);
    result.push_back(pool[selected]);pool[selected]=pool[population-i-1];
  }
  return result;
}
} // namespace msa
