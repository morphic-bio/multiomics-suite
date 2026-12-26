#include "msa/regulatory.hpp"
#include <fstream>
#include <iostream>
template<class T>void write(std::ofstream&f,const std::vector<T>&v){f.write(reinterpret_cast<const char*>(v.data()),v.size()*sizeof(T));}
int main(int argc,char**argv){try{
 if(argc!=5 && argc!=6)return 2;auto chroms=msa::read_chrom_sizes(std::string(argv[1])+".fai");std::ifstream in(argv[2]);int nc,np,ng;in>>nc>>np>>ng;std::vector<std::string>names(nc);for(auto&n:names)in>>n;std::vector<msa::Interval>peaks(np);
 for(auto&p:peaks){int c;double gc;in>>p.name>>c>>p.start>>p.end>>gc;p.chrom=chroms.find(names[c]);}
 auto sequences=msa::peak_sequences(argv[1],peaks,chroms);auto motifs=msa::read_jaspar(argv[3]);msa::MotifScanOptions o;o.threads=1;o.background="sequence";o.gc_denominator="all";o.short_policy="max-score";if(argc==6)o.precision=std::stoi(argv[5]);
 auto matches=msa::scan_motifs(sequences,motifs,o);std::ofstream out(std::string(argv[4])+"-matches.bin",std::ios::binary);const auto&x=matches.matrix;write(out,std::vector<int64_t>{x.n_rows,x.n_cols,int64_t(x.data.size())});write(out,x.indptr);write(out,x.indices);write(out,x.data);out.close();
 std::ofstream gc(std::string(argv[4])+"-gc.bin",std::ios::binary);write(gc,matches.gc);
 std::ofstream(std::string(argv[4])+"-record.json")<<matches.record.to_json()<<'\n';
 std::ofstream ids(std::string(argv[4])+"-motifs.tsv");ids<<"id\tname\n";for(auto&m:motifs)ids<<m.id<<'\t'<<m.name<<'\n';return 0;
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
