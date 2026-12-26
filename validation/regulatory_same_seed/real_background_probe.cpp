#include "msa/regulatory.hpp"
#include "msa/common.hpp"
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
template<class T> void read(std::ifstream& f,std::vector<T>& x,size_t n){x.resize(n);f.read(reinterpret_cast<char*>(x.data()),n*sizeof(T));if(!f)throw std::runtime_error("short input");}
msa::CsrMatrix matrix(std::ifstream& f){std::vector<int64_t> h;read(f,h,3);msa::CsrMatrix x;x.n_rows=h[0];x.n_cols=h[1];read(f,x.indptr,h[0]+1);read(f,x.indices,h[2]);read(f,x.data,h[2]);x.validate("probe input");return x;}
template<class T>void write(const std::string& path,const std::vector<T>& v){std::ofstream f(path,std::ios::binary);f.write(reinterpret_cast<const char*>(v.data()),v.size()*sizeof(T));if(!f)throw std::runtime_error("write failed");}
int main(int argc,char** argv){try{
 if(argc!=4 && argc!=5)return 2;std::ifstream f(argv[1],std::ios::binary);auto counts=matrix(f);auto matches=matrix(f);std::vector<double>gc;read(f,gc,counts.n_cols);
 msa::BackgroundOptions o;o.draw="chromvar";o.seed=std::stoull(argv[2]);
 auto bg=msa::background_peaks(counts,gc,o);std::vector<int32_t> indices;for(auto v:bg.values)indices.push_back(v);write(std::string(argv[3])+"-background.bin",indices);
 const int threads=argc==5 ? std::stoi(argv[4]) : 1;
 auto cv=msa::chromvar(counts,matches,bg,threads);write(std::string(argv[3])+"-deviations.bin",cv.deviations.values);write(std::string(argv[3])+"-z.bin",cv.z.values);
 std::cout<<counts.n_rows<<" cells, "<<counts.n_cols<<" peaks, "<<matches.n_cols<<" motifs\n";return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
