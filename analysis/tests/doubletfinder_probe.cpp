// Validation-only exports and fixed-parent hook; never a production input path.
#include "msa/doubletfinder.hpp"
#include "msa/doubletfinder_rng.hpp"
#include "msa/h5io.hpp"
#include "msa/common.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>

int main(int argc,char** argv) {
  try {
    if(argc==4 && std::string(argv[1])=="rng") {
      std::filesystem::path out(argv[2]);const auto seed=std::stoull(argv[3]);
      if(!std::filesystem::create_directories(out)) throw std::runtime_error("output must be new");
      auto write=[&](const std::string& name,const auto& values) {
        std::ofstream f(out/name,std::ios::binary);
        f.write(reinterpret_cast<const char*>(values.data()),values.size()*sizeof(values[0]));
      };
      msa::DoubletFinderRng uniform(seed),normal(seed);std::vector<double> u(4096),z(4096);
      for(auto& x:u) x=uniform.uniform();for(auto& x:z) x=normal.normal();
      write("uniform.bin",u);write("normal.bin",z);
      for(int64_t n:{1,2,3,16,17,384,3011,10000,12223,65535,65536,65537,2147483647}) {
        msa::DoubletFinderRng sampler(seed);std::vector<int64_t> draws(1024);
        for(auto& x:draws) x=sampler.below(n);
        write("integers_"+std::to_string(n)+".bin",draws);
      }
      for(int64_t n:{1,2,384,12223,10000001}) {
        msa::DoubletFinderRng sampler(seed);
        write("subset_"+std::to_string(n)+".bin",sampler.sample_without_replacement(n,std::min<int64_t>(n,10000)));
      }
      msa::DoubletFinderRng after(seed);for(int i=0;i<1999;++i) after.normal();
      std::vector<int64_t> draws(1024);for(auto& x:draws) x=after.below(10000);
      write("after_normals.bin",draws);return 0;
    }
    if(argc==3 && std::string(argv[1])=="bc") {
      std::ifstream f(argv[2]);double v;std::vector<double> x;while(f>>v) x.push_back(v);
      std::cout<<std::setprecision(17)<<msa::doubletfinder_bimodality(x)<<'\n';return 0;
    }
    if(argc<4 || argc>6) throw std::runtime_error("usage: doubletfinder_probe input.h5ad out seed [R-export-dir] [pK]");
    auto data=msa::read_h5ad(argv[1]);std::filesystem::path out(argv[2]);
    if(!std::filesystem::create_directories(out)) throw std::runtime_error("output must be new");
    msa::DoubletFinderOptions opt;opt.seed=std::stoull(argv[3]);
    if(const char* t=std::getenv("DF_PCA_TOLERANCE")) opt.pca_tolerance=std::stod(t);
    if(const char* c=std::getenv("DF_LOESS_CUT")) opt.loess_cut_after_run=std::string(c)=="after";
    if(const char* w=std::getenv("DF_PCA_EXTRA_WORK")) opt.pca_extra_work=std::stoi(w);
    if(const char* a=std::getenv("DF_ANNOTATION_ANNOY")) opt.annotation_annoy=std::string(a)=="yes";
    if(const char* a=std::getenv("DF_SCALE_ARITHMETIC")) opt.seurat_sparse_scale=std::string(a)=="seurat";
    if(const char* a=std::getenv("DF_LOESS_ARITHMETIC")) opt.seurat_loess_order=std::string(a)=="seurat5";
    if(const char* n=std::getenv("OMP_NUM_THREADS")) opt.threads=std::stoi(n);
    msa::set_num_threads(opt.threads);
    if(argc==6) opt.pK=std::stod(argv[5]);
    msa::DoubletFinderFixed fixed;msa::DoubletFinderTrace trace;
    if(argc>=5) {
      std::filesystem::path src(argv[4]);
      auto pairs=[&](std::string name) {
        std::ifstream f(src/name);std::string header;std::getline(f,header);
        std::vector<std::pair<int64_t,int64_t>> result;int64_t a,b;
        while(f>>a>>b) result.emplace_back(a,b);
        if(result.empty()) throw std::runtime_error("missing fixed parents "+name);return result;
      };
      fixed.final_parents=pairs("final1_parents.tsv");
      if(opt.pK<0) for(int i=1;i<=6;++i) fixed.sweep_parents.push_back(pairs("sweep"+std::to_string(i)+"_parents.tsv"));
      std::ifstream subset(src/"sweep_subset.tsv");std::string h;std::getline(subset,h);int64_t i;
      while(subset>>i) fixed.sweep_subset.push_back(i);
      std::ifstream labels(src/"clusters.tsv");std::getline(labels,h);std::string barcode;int label;
      while(labels>>barcode>>label) fixed.annotations.push_back(label);
      if(std::getenv("DF_USE_REFERENCE_FEATURES")) {
        std::map<std::string,int64_t> indices;
        for(size_t j=0;j<data.var.index.size();++j) indices[data.var.index[j]]=j;
        std::ifstream features(src/"initial_scaled_features.tsv");std::getline(features,h);std::string gene;
        while(features>>gene) {
          auto it=indices.find(gene);
          if(it==indices.end()) throw std::runtime_error("unknown fixed feature "+gene);
          fixed.scaling_features.push_back(it->second);
        }
        if(fixed.scaling_features.empty()) throw std::runtime_error("missing fixed scaling features");
      }
    }
    auto r=msa::doubletfinder(data.counts(),opt,&trace,argc>=5?&fixed:nullptr);
    // Same parent source and seed: production optimization must preserve every
    // score and call exactly, including pK selection and homotypic adjustment.
    if(std::getenv("DF_CHECK_FAST_PATH")) {
      auto fast=msa::doubletfinder(data.counts(),opt,nullptr,argc>=5?&fixed:nullptr);
      if(fast.score!=r.score || fast.predicted!=r.predicted || fast.pK!=r.pK || fast.homotypic_proportion!=r.homotypic_proportion)
        throw std::runtime_error("DoubletFinder production and diagnostic paths differ");
      r.record["production_trace_equivalence"]=true;
    }
    msa::Value shapes=msa::Value::dict();
    auto matrix=[&](const std::string& name,const msa::DenseMatrix& x) {
      std::ofstream f(out/(name+".bin"),std::ios::binary);
      f.write(reinterpret_cast<const char*>(x.values.data()),x.values.size()*sizeof(double));
      shapes[name]=std::vector<int64_t>{x.rows,x.cols};
    };
    auto step=[&](std::string prefix,const msa::DoubletFinderStep& st) {
      std::ofstream parents(out/(prefix+"_parents.tsv"));parents<<"a\tb\n";
      for(auto p:st.parents) parents<<p.first<<'\t'<<p.second<<'\n';
      shapes[prefix+"_pca_features"]=st.pca_features;
      matrix(prefix+"_scaled",st.scaled);matrix(prefix+"_pcs",st.pcs);matrix(prefix+"_scores",st.scores);
      std::ofstream f(out/(prefix+"_features.tsv"));f<<"feature\n";
      for(auto j:st.features) f<<data.var.index[j]<<'\n';
      std::ofstream sf(out/(prefix+"_scaled_features.tsv"));sf<<"feature\n";
      for(auto j:st.scaled_features) sf<<data.var.index[j]<<'\n';
      std::ofstream hv(out/(prefix+"_hvg.tsv"));hv<<std::setprecision(17)<<"feature\tmean\tvariance\texpected\tstandardized\n";
      for(size_t j=0;j<st.hvg.mean.size();++j) hv<<data.var.index[j]<<'\t'<<st.hvg.mean[j]<<'\t'<<st.hvg.variance[j]<<'\t'<<st.hvg.variance_expected[j]<<'\t'<<st.hvg.variance_standardized[j]<<'\n';
      if(!st.annotations.empty()) {std::ofstream cl(out/"clusters.tsv");cl<<"barcode\tcluster\n";
        for(size_t j=0;j<st.annotations.size();++j) cl<<data.obs.index[j]<<'\t'<<st.annotations[j]<<'\n';}
    };
    step("initial",trace.initial);step("final1",trace.final);
    for(size_t j=0;j<trace.sweep.size();++j) step("sweep"+std::to_string(j+1),trace.sweep[j]);
    std::ofstream(out/"shapes.json")<<shapes.to_json()<<'\n';
    std::ofstream(out/"record.json")<<r.record.to_json()<<'\n';
    auto stat_table=[&](const char* key,const std::vector<std::string>& cols) {
      auto* table=r.record.find(key);if(!table) return;
      std::ofstream f(out/(std::string(key)+".tsv"));f<<std::setprecision(17);
      for(size_t j=0;j<cols.size();++j) f<<(j?"\t":"")<<cols[j];f<<'\n';
      for(const auto& row:table->items()) {for(size_t j=0;j<cols.size();++j) f<<(j?"\t":"")<<row.second.find(cols[j])->as_float();f<<'\n';}
    };
    stat_table("sweep_statistics",{"pN","pK","BCreal"});
    stat_table("pK_selection",{"pK","MeanBC","VarBC","BCmetric"});
    std::ofstream f(out/"aggregate.tsv");f<<std::setprecision(17)<<"barcode\tscore\tclass\n";
    for(size_t i=0;i<r.score.size();++i) f<<data.obs.index[i]<<'\t'<<r.score[i]<<'\t'<<(r.predicted[i]?"doublet":"singlet")<<'\n';
  } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
