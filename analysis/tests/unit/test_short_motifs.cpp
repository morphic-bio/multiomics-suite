#include "msa/short_motifs.hpp"
#include "msa/common.hpp"
#include "test.hpp"
#include <algorithm>
#include <cctype>
#include <random>
using namespace msa;
namespace {
AnchorCounts brute(std::string s,const std::string& w,int m,int summit,int window) {
  for(char& c:s) c=std::toupper(c);
  const auto r=reverse_complement(w);AnchorCounts out;
  for(size_t i=0;i+w.size()<=s.size();++i) {
    bool valid=true;int df=0,dr=0;
    for(size_t j=0;j<w.size();++j) {
      valid&=std::string("ACGT").find(s[i+j])!=std::string::npos;
      df+=s[i+j]!=w[j];dr+=s[i+j]!=r[j];
    }
    if(!valid) continue;
    bool central=std::abs(double(i)+(w.size()-1)/2.-summit)<=window;
    ++out.valid;out.central_valid+=central;
    if(std::min(df,dr)<=m) {++out.count;out.central+=central;}
  }
  return out;
}
Motif motif(const std::string& word) {
  Motif m;m.id="M";m.name="TF";
  for(char c:word) {std::array<double,4> x{};x[std::string("ACGT").find(c)]=100;m.counts.push_back(x);}
  return m;
}
}
TEST(packed_hamming_matches_independent_brute_force) {
  std::mt19937 rng(20260928);
  for(int trial=0;trial<500;++trial) {
    int n=1+rng()%180,l=1+rng()%70,m=std::min(l,int(rng()%3)),w=rng()%80,summit=rng()%n;
    std::string s(n,'A'),word(l,'A');
    for(char& c:s) c="ACGTacgtNN"[rng()%10];
    for(char& c:word) c="ACGT"[rng()%4];
    if(trial%2 && n>=l) s.replace(rng()%(n-l+1),l,trial%3 ? word:reverse_complement(word));
    auto a=count_anchors(PackedDna(s),word,m,summit,w),b=brute(s,word,m,summit,w);
    CHECK_EQ(a.count,b.count);CHECK_EQ(a.central,b.central);
    CHECK_EQ(a.valid,b.valid);CHECK_EQ(a.central_valid,b.central_valid);
  }
  for(const auto& w:{"ATAT","AAAA","ACGT","A","ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"})
    for(const auto& s:{"ATATATAT","aaaanaaaa","NNNN","ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"})
      for(int m=0;m<=std::min(2,int(std::string(w).size()));++m) {
        auto a=count_anchors(PackedDna(s),w,m,2,1),b=brute(s,w,m,2,1);
        CHECK_EQ(a.count,b.count);CHECK_EQ(a.central,b.central);
      }
  auto even=count_anchors(PackedDna("AAAA"),"AA",0,1,0);CHECK_EQ(even.central,0);
  auto pal=count_anchors(PackedDna("ATATAT"),"ATAT",0,2,50);CHECK_EQ(pal.count,2);
}
TEST(anchor_union_probability_matches_enumeration) {
  for(const auto& w:{"ATAT","AACC","A","AAAA"}) for(int m=0;m<=std::min(2,int(std::string(w).size()));++m)
    for(double gc:{.2,.5,.8}) {
      const int l=std::string(w).size();double expected=0;
      for(int code=0;code<(1<<(2*l));++code) {
        std::string s(l,'A');double p=1;int x=code;
        for(char& c:s) {int b=x&3;x>>=2;c="ACGT"[b];p*=b==1 || b==2 ? gc/2:(1-gc)/2;}
        if(brute(s,w,m,0,50).count) expected+=p;
      }
      CHECK_NEAR(anchor_probability(w,m,gc),expected,1e-12);
    }
}
TEST(short_poisson_cluster_and_union_accounting) {
  auto a=short_null(1./2048,496,100);
  CHECK_EQ(a.threshold,2);CHECK(a.cluster<=a.summit);
  CHECK(a.combined>=a.summit);CHECK(a.combined>=a.cluster);CHECK(a.combined<=a.summit+a.cluster);
  CHECK_NEAR(a.summit,1-std::exp(-100./2048),1e-14);
  auto none=short_null(.01,50,0);CHECK_EQ(none.threshold,51);CHECK_EQ(none.cluster,0);
  auto empty=short_null(.001,0,0);CHECK_EQ(empty.combined,0);
}
TEST(short_policy_only_changes_unattainable_profiles) {
  auto shortm=motif("AACC");shortm.id="short";
  auto longm=motif("AACCGTACGTAC");longm.id="long";
  std::vector<std::string> seqs;
  for(int i=0;i<12;++i) {
    std::string s(501,'G');s.replace(245,12,"AACCGTACGTAC");s.replace(50,4,"AACC");
    for(size_t j=0;j<200;++j) s[j]="ACGT"[(j+i)%4];seqs.push_back(s);
  }
  MotifScanOptions o;o.summits.assign(seqs.size(),250);
  auto strict=scan_motifs(seqs,{shortm,longm},o);
  o.short_policy="summit-or-cluster";auto fallback=scan_motifs(seqs,{shortm,longm},o);
  auto a=transpose(strict.matrix),b=transpose(fallback.matrix);
  CHECK_EQ(a.indptr[2]-a.indptr[1],b.indptr[2]-b.indptr[1]);
  CHECK_EQ(strict.record.find("motif_status")->as_string_array()[0],"unattainable_pvalue");
  CHECK_EQ(fallback.record.find("motif_status")->as_string_array()[0],"short_summit-or-cluster_fallback");
  CHECK(fallback.matrix.nnz()>strict.matrix.nnz());
  auto tie=motif("A");tie.counts[0]={1,1,1,1};CHECK_EQ(motif_consensus(tie),"A");
}
