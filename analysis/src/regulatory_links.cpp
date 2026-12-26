// Signac LinkPeaks/MatchRegionStats procedure (MIT). R sampling and singleton
// density behavior are independent implementations checked through public APIs.
#include "msa/regulatory.hpp"
#include "msa/regulatory_rng.hpp"
#include "msa/common.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <memory>
#include <regex>

namespace msa {
namespace {
constexpr double missing=std::numeric_limits<double>::quiet_NaN();
struct Moments {std::vector<double> mean,sd;std::vector<int64_t> detected;};
Moments moments(const CsrMatrix& x) {
  Moments m;m.mean.resize(x.n_rows);m.sd.resize(x.n_rows);m.detected.resize(x.n_rows);
  for(int64_t i=0;i<x.n_rows;++i) {
    double sum=0,square=0;
    for(auto k=x.indptr[i];k<x.indptr[i+1];++k) {sum+=x.data[k];square+=double(x.data[k])*x.data[k];m.detected[i]+=x.data[k]>0;}
    m.mean[i]=sum/x.n_cols;m.sd[i]=std::sqrt(std::max(0.,square-sum*sum/x.n_cols));
  }
  return m;
}
double cor(const CsrMatrix& a,int64_t p,const std::vector<double>& dense,
           const Moments& am,const Moments& rm,int64_t g) {
  double cross=0;for(auto k=a.indptr[p];k<a.indptr[p+1];++k)cross+=a.data[k]*dense[a.indices[k]];
  return (cross-a.n_cols*am.mean[p]*rm.mean[g])/(am.sd[p]*rm.sd[g]);
}
void adjust(std::vector<double>& p) {
  std::vector<size_t> order(p.size());std::iota(order.begin(),order.end(),0);
  std::sort(order.begin(),order.end(),[&](size_t a,size_t b){return p[a]<p[b];});
  double prev=1;for(size_t i=p.size();i>0;--i){auto j=order[i-1];prev=std::min(prev,p[j]*p.size()/i);p[j]=prev;}
}
}
LinkResult configured_peak_gene_links(const CsrMatrix& atac,const CsrMatrix& rna,
    const std::vector<Interval>& peaks,const std::vector<Gene>& genes,const std::vector<double>& gc,
    const LinkOptions& o) {
  atac.validate("link ATAC");rna.validate("link RNA");
  if((o.window!="overlap" && o.window!="midpoint") ||
     (o.detection!="more" && o.detection!="at-least") ||
     (o.sampler!="signac" && o.sampler!="native") ||
     (o.rng!="r" && o.rng!="native") ||
     (o.pcolumn!="one-sided" && o.pcolumn!="two-sided") ||
     (o.adjustment!="none" && o.adjustment!="bh") ||
     (o.trans!="prefix" && o.trans!="chromosome"))fail("invalid link rule");
  if(o.rng=="r" && o.seed>2147483647u)fail("R-compatible seed must be in [0, 2147483647]");
  if(atac.n_rows<2 || atac.n_rows!=rna.n_rows || peaks.size()!=atac.n_cols || genes.size()!=rna.n_cols ||
     gc.size()!=peaks.size() || o.backgrounds<2 || o.min_cells<0 || o.min_peaks<1 || o.distance<0 ||
     o.threads<1 || !(o.min_correlation>=0 && o.min_correlation<1) || !(o.pvalue>0 && o.pvalue<=1)) fail("invalid link inputs");
  for(float v:atac.data)if(!std::isfinite(v)||v<0)fail("invalid ATAC link values");
  for(float v:rna.data)if(!std::isfinite(v))fail("invalid RNA link values");
  auto a=transpose(atac),r=transpose(rna);auto am=moments(a),rm=moments(r);
  auto detected=[&](int64_t n){return o.detection=="more" ? n>o.min_cells : n>=o.min_cells;};
  const auto counts=col_sums(atac);
  std::vector<std::array<double,3>> bias(peaks.size());
  for(size_t p=0;p<peaks.size();++p) {
    if(!std::isfinite(gc[p]) || gc[p]<0 || gc[p]>1 || peaks[p].chrom<0 || peaks[p].end<=peaks[p].start)fail("invalid peak covariates");
    bias[p]={gc[p]*100,counts[p],double(peaks[p].end-peaks[p].start)};
  }
  auto native_bias=bias;
  if(o.sampler=="native") {
    for(size_t p=0;p<peaks.size();++p)native_bias[p]={gc[p],std::log1p(counts[p]),std::log(bias[p][2])};
    for(int d=0;d<3;++d) {
      double mean=0,var=0;for(auto& b:native_bias)mean+=b[d];mean/=native_bias.size();
      for(auto& b:native_bias)var+=(b[d]-mean)*(b[d]-mean);
      const double sd=std::sqrt(var/std::max<size_t>(1,native_bias.size()-1));
      for(auto& b:native_bias)b[d]=sd>0 ? (b[d]-mean)/sd : b[d]-mean;
    }
  }
  std::unique_ptr<DoubletFinderRng> rr;if(o.rng=="r")rr=std::make_unique<DoubletFinderRng>(o.seed);
  Rng native(o.seed);auto uniform=[&]{return rr ? rr->uniform() : native.uniform();};
  LinkResult result;std::vector<std::string> gn,pn,status;std::vector<int64_t> distance,nbg;
  std::vector<double> scores,zs,ps,means,sds,all_p;std::vector<int64_t> returned_indices;
  int64_t correlated=0,screened=0;
  std::vector<double> dense(r.n_cols),weights;std::vector<int64_t> pool,selected;
  for(int64_t g=0;g<r.n_rows;++g) {
    if(genes[g].chrom<0 || !detected(rm.detected[g]))continue;
    if(!(rm.sd[g]>0) && o.sampler!="signac")continue;
    const auto tss=genes[g].strand=='-' ? genes[g].end-1 : genes[g].start;
    std::vector<int64_t> cis;
    for(size_t p=0;p<peaks.size();++p) {
      if(peaks[p].chrom!=genes[g].chrom || !detected(am.detected[p]) ||
         (!(am.sd[p]>0) && o.sampler!="signac"))continue;
      const bool inside=o.window=="overlap" ? peaks[p].end>tss-o.distance && peaks[p].start<=tss+o.distance :
         std::abs((peaks[p].start+peaks[p].end)/2-tss)<=o.distance;
      if(inside)cis.push_back(p);
    }
    if(cis.size()<static_cast<size_t>(o.min_peaks))continue;
    if(!(rm.sd[g]>0))fail("undefined Signac correlation for constant gene: "+genes[g].name);
    for(auto k=r.indptr[g];k<r.indptr[g+1];++k)dense[r.indices[k]]=r.data[k];
    pool.clear();
    std::string chrom;
    std::regex chromosome_prefix;
    bool regex_prefix=false;
    if(o.trans=="prefix") {
      if(genes[g].chrom>=o.chromosome_names.size())fail("Signac trans rule requires chromosome names");
      chrom=o.chromosome_names[genes[g].chrom];
      regex_prefix=chrom.find_first_of(".^$|()[]*+?{}\\")!=std::string::npos;
      if(regex_prefix)chromosome_prefix=std::regex("^"+chrom,std::regex::extended);
    }
    for(size_t q=0;q<peaks.size();++q) {
      const bool trans=o.trans=="prefix" ?
          (regex_prefix ? !std::regex_search(peaks[q].name,chromosome_prefix) : peaks[q].name.compare(0,chrom.size(),chrom)!=0) :
          peaks[q].chrom!=genes[g].chrom;
      if(trans && detected(am.detected[q]) && (am.sd[q]>0 || o.sampler=="signac"))pool.push_back(q);
    }
    for(auto p:cis) {
      const auto index=correlated++;all_p.push_back(1);
      const double score=cor(a,p,dense,am,rm,g);
      if(!std::isfinite(score))fail("undefined Signac correlation for constant peak: "+peaks[p].name);
      if(!(std::abs(score)>o.min_correlation))continue;
      ++screened;selected.clear();
      if(o.sampler=="signac") {
        if(pool.size()<static_cast<size_t>(o.backgrounds))fail("Signac links require the requested number of trans background peaks");
        weights.resize(pool.size());
        for(size_t j=0;j<pool.size();++j) {
          const auto q=pool[j];double w=1;
          for(int d=0;d<3;++d)w*=signac_singleton_density_weight(bias[p][d],bias[q][d]);
          weights[j]=w;
        }
        for(auto j:weighted_sample_without_replacement(uniform,weights,o.backgrounds))selected.push_back(pool[j]);
      } else {
        // Preserve the native once-per-peak exponential-race convention when
        // choosing that sampler with an explicitly configured rule.
        const auto local_seed=derive_seed(o.seed,"link:"+std::to_string(p));
        Rng nr(local_seed);std::unique_ptr<DoubletFinderRng> rlocal;
        if(o.rng=="r")rlocal=std::make_unique<DoubletFinderRng>(local_seed&0x7fffffffu);
        std::vector<std::pair<double,int64_t>> keys;
        for(auto q:pool) {
          double dist=0;for(int d=0;d<3;++d){double x=native_bias[q][d]-native_bias[p][d];dist+=x*x;}
          const double u=rlocal ? rlocal->uniform() : nr.uniform();
          keys.emplace_back(std::log(-std::log(std::max(1e-15,u)))+dist/2,q);
        }
        const auto n=std::min<size_t>(o.backgrounds,keys.size());std::partial_sort(keys.begin(),keys.begin()+n,keys.end());
        for(size_t j=0;j<n;++j)selected.push_back(keys[j].second);
      }
      if(o.capture_backgrounds){result.tested_pairs.emplace_back(p,g);result.background_draws.push_back(selected);}
      std::vector<double> bg;bg.reserve(selected.size());double mean=0,var=0;
      for(auto q:selected){double v=cor(a,q,dense,am,rm,g);if(!std::isfinite(v))fail("undefined Signac background correlation: "+peaks[q].name);bg.push_back(v);mean+=v;}
      if(!bg.empty())mean/=bg.size();
      for(auto v:bg)var+=(v-mean)*(v-mean);
      const double sd=bg.size()>1 ? std::sqrt(var/(bg.size()-1)) : 0;
      const bool ok=sd>0 && std::isfinite(sd);
      const double z=ok ? (score-mean)/sd : missing;
      const double one=ok ? .5*std::erfc(std::abs(z)/std::sqrt(2.)) : 1;
      const double pv=o.pcolumn=="one-sided" ? one : 2*one;
      all_p.back()=ok ? pv : 1;
      if(o.pvalue<1 && !(ok && one<o.pvalue))continue;
      result.table.index.push_back(std::to_string(index));returned_indices.push_back(index);
      gn.push_back(genes[g].name);pn.push_back(peaks[p].name);status.push_back(ok ? "ok" : "insufficient_or_constant_background");
      distance.push_back((peaks[p].start+peaks[p].end)/2-tss);nbg.push_back(bg.size());
      scores.push_back(score);zs.push_back(z);ps.push_back(ok ? pv : missing);means.push_back(bg.empty()?missing:mean);sds.push_back(bg.size()>1?sd:missing);
    }
    for(auto k=r.indptr[g];k<r.indptr[g+1];++k)dense[r.indices[k]]=0;
  }
  auto& out=result.table;out.add_str("gene",gn);out.add_str("peak",pn);out.add_i64("distance_to_tss",distance);
  out.add_f64("correlation",scores);out.add_f64("z",zs);out.add_f64("pval",ps);
  if(o.adjustment=="bh") {adjust(all_p);std::vector<double> adj;for(auto i:returned_indices)adj.push_back(all_p[i]);out.add_f64("padj",adj);}
  out.add_i64("background_count",nbg);out.add_f64("background_mean",means);out.add_f64("background_sd",sds);out.add_str("status",status);
  result.record["min_correlation"]=o.min_correlation;result.record["pvalue"]=o.pvalue;
  result.record["pairs_correlated"]=correlated;result.record["pairs_passing_min_correlation"]=screened;
  result.record["pairs_returned"]=int64_t(out.rows());result.record["bh_family_size"]=o.adjustment=="bh" ? correlated : 0;
  return result;
}
}  // namespace msa
