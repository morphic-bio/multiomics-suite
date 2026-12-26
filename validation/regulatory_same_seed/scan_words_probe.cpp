// Exhaustive short words through the native scanner, with uniform sequence background.
#include "msa/regulatory.hpp"
#include <fstream>
#include <iostream>
#include <set>
int main(int argc,char** argv){try{
 if(argc<5)return 2;
 const auto motifs=msa::read_jaspar(argv[1]);const std::string out=argv[2];
 const double pvalue=std::stod(argv[3]);std::set<std::string> wanted;
 for(int i=4;i<argc;++i)wanted.insert(argv[i]);
 std::ofstream hits(out);hits<<"id\tword\n";
 for(const auto&m:motifs){if(!wanted.count(m.id))continue;
  const size_t length=m.counts.size();if(length>8)throw std::runtime_error("probe limited to eight bases");
  std::vector<std::string> words,seqs;
  for(size_t j=0;j<(size_t(1)<<(2*length));++j){std::string word(length,'A');size_t value=j;
   for(size_t k=0;k<length;++k){word[k]="ACGT"[value%4];value/=4;}
   words.push_back(word);seqs.push_back("NN"+word+"NN");}
  msa::MotifScanOptions o;o.threads=1;o.background="sequence";o.gc_denominator="all";
  o.short_policy="max-score";o.pvalue=pvalue;
  const auto result=msa::scan_motifs(seqs,{m},o);
  for(size_t i=0;i<words.size();++i)if(result.matrix.indptr[i+1]>result.matrix.indptr[i])hits<<m.id<<'\t'<<words[i]<<'\n';
  std::ofstream(out+"."+m.id+".json")<<result.record.to_json()<<'\n';
 }
 return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
