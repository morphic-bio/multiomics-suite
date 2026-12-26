// Validation-only entry point: fixed parent pairs and double-precision intermediates.
#include "msa/h5io.hpp"
#include "msa/scrublet_compat.hpp"
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>

int main(int argc,char** argv) {
  try {
    if (argc==3 && std::string(argv[1])=="threshold") {
      std::ifstream in(argv[2]);std::vector<double> x;double v;
      while (in>>v) x.push_back(v);
      std::cout<<std::setprecision(17)<<msa::threshold_minimum_scrublet(x)<<'\n';return 0;
    }
    if (argc<4 || argc>5) throw std::runtime_error("usage: scrublet_probe input.h5ad out seed [parents.tsv]");
    const auto data=msa::read_h5ad(argv[1]);
    const std::filesystem::path out(argv[2]);
    if (!std::filesystem::create_directory(out)) throw std::runtime_error("output must be a new directory");
    auto options=msa::scrublet_package_defaults();options.score.seed=std::stoull(argv[3]);
    if (const auto threads=std::getenv("OMP_NUM_THREADS")) options.score.threads=std::stoi(threads);
    std::vector<std::pair<int64_t,int64_t>> pairs;
    if (argc==5) { std::ifstream in(argv[4]);int64_t a,b;while (in>>a>>b) pairs.emplace_back(a,b);
      if (pairs.empty()) throw std::runtime_error("missing parent pairs"); }
    msa::ScrubletTrace trace;
    auto r=msa::scrublet_rna_configured(data.counts(),options,&trace,argc==5?&pairs:nullptr);
    msa::Value shapes=msa::Value::dict();
    auto matrix=[&](const std::string& name,const msa::DenseMatrix& x) {
      std::ofstream f(out/(name+".bin"),std::ios::binary);
      f.write(reinterpret_cast<const char*>(x.values.data()),x.values.size()*sizeof(double));
      shapes[name]=std::vector<int64_t>{x.rows,x.cols};
    };
    matrix("normalized_obs",trace.normalized_obs);matrix("normalized_sim",trace.normalized_sim);
    matrix("scaled_obs",trace.scaled_obs);matrix("scaled_sim",trace.scaled_sim);
    matrix("pcs_obs",trace.pcs_obs);matrix("pcs_sim",trace.pcs_sim);
    shapes["genes"]=trace.genes;shapes["expression_filter"]=trace.expression_filter;
    std::ofstream(out/"trace.json")<<shapes.to_json()<<'\n';
    std::ofstream(out/"record.json")<<r.record.to_json()<<'\n';
    std::ofstream f(out/"scores.tsv");f<<std::setprecision(17)<<"barcode\tscore\terror\tcall\tavailable\n";
    for (size_t i=0;i<r.score.size();++i) f<<data.obs.index[i]<<'\t'<<r.score[i]<<'\t'<<r.error[i]<<'\t'<<r.predicted[i]<<'\t'<<r.call_available[i]<<'\n';
    std::ofstream sim(out/"simulated.tsv");sim<<std::setprecision(17)<<"score\terror\n";
    for (size_t i=0;i<r.score_sim.size();++i) sim<<r.score_sim[i]<<'\t'<<r.error_sim[i]<<'\n';
    std::ofstream neighbors(out/"neighbors.bin",std::ios::binary);
    neighbors.write(reinterpret_cast<const char*>(trace.neighbors.index.data()),trace.neighbors.index.size()*sizeof(trace.neighbors.index[0]));
  } catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
