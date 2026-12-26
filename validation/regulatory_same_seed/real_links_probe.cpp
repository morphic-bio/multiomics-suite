#include "msa/regulatory.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <unordered_map>

template<class T>void read(std::ifstream&f,std::vector<T>&v,size_t n){v.resize(n);f.read(reinterpret_cast<char*>(v.data()),n*sizeof(T));if(!f)throw std::runtime_error("short binary input");}
msa::CsrMatrix matrix(std::ifstream&f){std::vector<int64_t>h;read(f,h,3);msa::CsrMatrix x;x.n_rows=h[0];x.n_cols=h[1];read(f,x.indptr,h[0]+1);read(f,x.indices,h[2]);read(f,x.data,h[2]);return x;}
int main(int argc,char**argv){try{
 if(argc!=5 && argc!=6)return 2;std::ifstream f(argv[1],std::ios::binary),m(argv[2]);auto atac=matrix(f),rna=matrix(f);int nc,np,ng;m>>nc>>np>>ng;
 msa::LinkOptions o;o.configured=true;o.capture_backgrounds=true;o.seed=std::stoull(argv[3]);o.window="overlap";o.detection="more";o.sampler="signac";o.rng="r";o.pcolumn="one-sided";o.adjustment="none";o.trans="prefix";o.min_peaks=2;o.pvalue=1;
 if(argc==6){if(std::string(argv[5])!="--no-draws")return 2;o.capture_backgrounds=false;}
 o.chromosome_names.resize(nc);for(auto&c:o.chromosome_names)m>>c;std::vector<msa::Interval>peaks(np);std::vector<double>gc(np);std::vector<msa::Gene>genes(ng);
 for(int p=0;p<np;++p)m>>peaks[p].name>>peaks[p].chrom>>peaks[p].start>>peaks[p].end>>gc[p];
 for(auto&g:genes){m>>g.name>>g.chrom>>g.start>>g.end>>g.strand;g.id=g.name;}if(!m)throw std::runtime_error("short metadata");
 auto result=msa::configured_peak_gene_links(atac,rna,peaks,genes,gc,o);const auto&t=result.table;
 std::ofstream table(std::string(argv[4])+"-table.tsv");table<<std::setprecision(17)<<"gene\tpeak\tcorrelation\tz\tpval\n";
 for(size_t i=0;i<t.rows();++i)table<<t.find("gene")->str[i]<<'\t'<<t.find("peak")->str[i]<<'\t'<<t.find("correlation")->f64[i]<<'\t'<<t.find("z")->f64[i]<<'\t'<<t.find("pval")->f64[i]<<'\n';
 std::ofstream draws(std::string(argv[4])+"-draws.tsv");draws<<"gene\tpeak\tbackground\n";
 for(size_t i=0;i<result.tested_pairs.size();++i){auto [p,g]=result.tested_pairs[i];draws<<genes[g].name<<'\t'<<peaks[p].name<<'\t';for(size_t j=0;j<result.background_draws[i].size();++j)draws<<(j?",":"")<<peaks[result.background_draws[i][j]].name;draws<<'\n';}
 std::ofstream(std::string(argv[4])+"-record.json")<<result.record.to_json()<<'\n';return 0;
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
