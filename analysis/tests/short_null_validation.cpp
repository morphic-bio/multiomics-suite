// Validation driver for the registered GC-matched null simulation. Not a product command.
#include "msa/short_motifs.hpp"
#include "msa/common.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
int main(int argc,char** argv) {
  try {
    if(argc!=5) msa::fail("usage: msa_short_null_validation motifs.jaspar sequences.tsv mismatches output.tsv");
    std::ifstream in(argv[2]);std::string line;std::vector<msa::PackedDna> seqs;std::vector<double> gc;
    msa::MotifScanOptions opt;opt.max_mismatches=std::stoi(argv[3]);
    while(std::getline(in,line)) {
      std::istringstream row(line);std::string seq;int64_t summit;
      if(!(row>>summit>>seq)) msa::fail("invalid sequence TSV");
      int64_t n=0,g=0;for(char c:seq) if(c=='A'||c=='C'||c=='G'||c=='T') {++n;g+=c=='G'||c=='C';}
      if(!n) msa::fail("empty GC prior");
      seqs.emplace_back(seq);gc.push_back(double(g)/n);opt.summits.push_back(summit);
    }
    if(seqs.empty()) msa::fail("no null sequences");
    std::ofstream out(argv[4]);out<<std::setprecision(17)<<"motif_id\tN\tsummit_hits\tcluster_hits\tunion_hits\texpected_summit\texpected_cluster\texpected_union\n";
    for(const auto& motif:msa::read_jaspar(argv[1])) {
      if(opt.max_mismatches>motif.counts.size()) continue;
      auto peaks=msa::scan_short_motif(seqs,gc,motif,opt);
      int64_t ns=0,nc=0,nu=0;double ps=0,pc=0,pu=0;
      for(const auto& p:peaks) {ns+=bool(p.rule&4);nc+=bool(p.rule&8);nu+=bool(p.rule);ps+=p.null.summit;pc+=p.null.cluster;pu+=p.null.combined;}
      out<<motif.id<<'\t'<<peaks.size()<<'\t'<<ns<<'\t'<<nc<<'\t'<<nu<<'\t'<<ps/peaks.size()<<'\t'<<pc/peaks.size()<<'\t'<<pu/peaks.size()<<'\n';
    }
    if(!out) msa::fail("could not write calibration output");
  }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
