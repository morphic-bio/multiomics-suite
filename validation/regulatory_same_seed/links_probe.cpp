#include "msa/regulatory.hpp"
#include "msa/analysis_stage.hpp"
#include <fstream>
#include <iostream>
#include <iomanip>
#include <sstream>
int main(int argc,char**argv){try{
 if(argc!=3)return 2;std::ifstream f(argv[1]);uint64_t seed;int np,nc,ng,nchr;f>>seed>>np>>nc>>ng>>nchr;
 msa::LinkOptions o;o.seed=seed;o.configured=true;o.capture_backgrounds=true;o.window="overlap";o.detection="more";o.sampler="signac";o.rng="r";o.pcolumn="one-sided";o.adjustment="none";o.trans="prefix";o.min_peaks=2;o.pvalue=1;
 o.chromosome_names.resize(nchr);for(auto& n:o.chromosome_names)f>>n;
 std::vector<msa::Interval>peaks(np);std::vector<double>gc(np);std::vector<msa::Gene>genes(ng);
 for(int p=0;p<np;++p)f>>peaks[p].name>>peaks[p].chrom>>peaks[p].start>>peaks[p].end>>gc[p];
 for(auto& g:genes){f>>g.name>>g.chrom>>g.start>>g.end>>g.strand;g.id=g.name;}
 std::vector<msa::Triplet>atac,rna;
 for(int p=0;p<np;++p)for(int c=0;c<nc;++c){float v;f>>v;if(v)atac.push_back({c,p,v});}
 for(int g=0;g<ng;++g)for(int c=0;c<nc;++c){float v;f>>v;if(v)rna.push_back({c,g,v});}
 if(!f)throw std::runtime_error("short fixture input");
 auto result=msa::configured_peak_gene_links(msa::csr_from_triplets(nc,np,std::move(atac)),msa::csr_from_triplets(nc,ng,std::move(rna)),peaks,genes,gc,o);
 msa::Value out;out["table"]=msa::stage_table_value(result.table);out["record"]=result.record;
 for(const auto& column:out["table"].items())if(column.second.kind()==msa::Value::Kind::FloatArray){
   std::vector<std::string> values;for(double x:column.second.as_float_array()){std::ostringstream s;s<<std::setprecision(17)<<x;values.push_back(s.str());}
   out["numeric_17"][column.first]=values;
 }
 for(size_t i=0;i<result.tested_pairs.size();++i){auto& row=out["draws"][std::to_string(i)];row["gene"]=genes[result.tested_pairs[i].second].name;row["peak"]=peaks[result.tested_pairs[i].first].name;std::vector<std::string>bg;for(auto p:result.background_draws[i])bg.push_back(peaks[p].name);row["background"]=bg;}
 std::ofstream(argv[2])<<out.to_json()<<'\n';return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
