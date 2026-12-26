#include "msa/short_motifs.hpp"
#include "msa/common.hpp"
#include <boost/math/distributions/poisson.hpp>
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>

namespace msa {
namespace {
int base(char c) {
  switch (c) {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': return 3;
    default: return -1;
  }
}
std::vector<uint64_t> pack_word(const std::string& word) {
  std::vector<uint64_t> out((word.size()+31)/32);
  for (size_t i=0; i<word.size(); ++i) {
    int b=base(word[i]);
    if (b<0) fail("consensus must contain only A/C/G/T");
    out[i/32] |= uint64_t(b) << (2*(i%32));
  }
  return out;
}
bool match(const PackedDna& s, size_t start, const std::vector<uint64_t>& word, size_t length, int m) {
  int distance=0;
  for (size_t j=0; j<length; j+=32) {
    size_t n=std::min(size_t(32),length-j);
    uint64_t mask=n==32 ? UINT64_MAX : (uint64_t(1) << (2*n))-1;
    uint64_t x=(s.words[start+j]^word[j/32])&mask;
    distance+=__builtin_popcountll((x|(x>>1))&UINT64_C(0x5555555555555555));
    if (distance>m) return false;
  }
  return true;
}
double tail(int64_t k, double lambda) {
  if (lambda<=0) return 0;
  return boost::math::cdf(boost::math::complement(boost::math::poisson_distribution<double>(lambda),double(k-1)));
}
}
PackedDna::PackedDna(const std::string& s):words(s.size()),invalid_prefix(s.size()+1) {
  uint64_t word=0;
  for (size_t i=s.size(); i>0; --i) {
    int b=base(s[i-1]);
    word=(word<<2)|uint64_t(std::max(0,b));
    words[i-1]=word;
  }
  for (size_t i=0;i<s.size();++i) invalid_prefix[i+1]=invalid_prefix[i]+(base(s[i])<0);
}
std::string motif_consensus(const Motif& motif) {
  if (motif.counts.empty()) fail("empty motif consensus");
  std::string out;
  for (const auto& row:motif.counts)
    out.push_back("ACGT"[std::max_element(row.begin(),row.end())-row.begin()]);
  return out;
}
std::string reverse_complement(const std::string& word) {
  std::string out;
  for (auto it=word.rbegin();it!=word.rend();++it) {
    int b=base(*it); if (b<0) fail("invalid consensus base");
    out.push_back("TGCA"[b]);
  }
  return out;
}
AnchorCounts count_anchors(const PackedDna& s,const std::string& word,int m,int64_t summit,int w) {
  if (word.empty() || m<0 || m>word.size() || w<0 || summit<0 || summit>=s.words.size())
    fail("invalid short motif/summit parameters");
  auto fw=pack_word(word),rv=pack_word(reverse_complement(word));
  AnchorCounts out;
  for (size_t i=0;i+word.size()<=s.words.size();++i) {
    if (s.invalid_prefix[i+word.size()]!=s.invalid_prefix[i]) continue;
    bool central=std::abs(int64_t(2*i+word.size()-1)-2*summit)<=2*int64_t(w);
    ++out.valid; out.central_valid+=central;
    if (match(s,i,fw,word.size(),m) || match(s,i,rv,word.size(),m)) {
      ++out.count; out.central+=central;
    }
  }
  return out;
}
double anchor_probability(const std::string& word,int m,double gc) {
  if (word.empty() || m<0 || m>word.size() || !std::isfinite(gc) || gc<0 || gc>1)
    fail("invalid anchor null parameters");
  gc=std::clamp(gc,.01,.99);
  const double bg[4]={(1-gc)/2,gc/2,gc/2,(1-gc)/2};
  auto rc=reverse_complement(word);
  const int cap=m+1,n=cap+1;
  std::vector<double> prob(n*n,0); prob[0]=1;
  for (size_t j=0;j<word.size();++j) {
    std::vector<double> next(n*n,0);
    for (int a=0;a<n;++a) for (int b=0;b<n;++b) if (prob[a*n+b])
      for (int x=0;x<4;++x) next[std::min(cap,a+(x!=base(word[j])))*n+std::min(cap,b+(x!=base(rc[j])))]+=prob[a*n+b]*bg[x];
    prob.swap(next);
  }
  double q=0;
  for (int a=0;a<n;++a) for (int b=0;b<n;++b) if (a<=m || b<=m) q+=prob[a*n+b];
  return std::clamp(q,0.,1.);
}
ShortNull short_null(double q,int64_t valid,int64_t central) {
  if (!std::isfinite(q) || q<0 || q>1 || valid<0 || central<0 || central>valid)
    fail("invalid short motif null counts");
  ShortNull out;
  out.q=q;out.lambda=q*valid;
  const double lc=q*central,ld=q*(valid-central);
  out.summit=-std::expm1(-lc);
  out.threshold=valid+1;
  if (out.summit>0) {
    int64_t low=2,high=valid+1;
    while(low<high) {
      int64_t mid=low+(high-low)/2;
      if(tail(mid,out.lambda)<=out.summit) high=mid; else low=mid+1;
    }
    out.threshold=low;
    if(low<=valid) out.cluster=tail(low,out.lambda);
  }
  out.combined=std::min(1.,out.summit+(out.threshold<=valid ? std::exp(-lc)*tail(out.threshold,ld) : 0));
  return out;
}
std::vector<ShortPeak> scan_short_motif(const std::vector<PackedDna>& seqs,const std::vector<double>& gc,
                                      const Motif& motif,const MotifScanOptions& o) {
  if(seqs.size()!=gc.size() || seqs.size()!=o.summits.size()) fail("short motif metadata dimensions differ");
  auto word=motif_consensus(motif);
  std::map<double,double> qcache;
  std::vector<ShortPeak> out(seqs.size());
  for(size_t i=0;i<seqs.size();++i) {
    auto it=qcache.find(gc[i]);
    if(it==qcache.end()) it=qcache.emplace(gc[i],anchor_probability(word,o.max_mismatches,gc[i])).first;
    auto& p=out[i];
    p.anchors=count_anchors(seqs[i],word,o.max_mismatches,o.summits[i],o.summit_window);
    p.null=short_null(it->second,p.anchors.valid,p.anchors.central_valid);
    p.rule=(p.anchors.central>0 ? 4:0) | (p.anchors.count>=p.null.threshold ? 8:0);
  }
  return out;
}
}
