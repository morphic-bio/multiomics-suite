// Scrublet 0.2.3 preprocessing and uncertainty calculations, adapted from the MIT
// implementation. Copyright (c) 2018 Samuel Wolock. See licenses/Scrublet-MIT.txt.
#include "msa/scrublet_compat.hpp"
#include "msa/common.hpp"
#include "msa/normalize.hpp"
#include "msa/numerics.hpp"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <random>

namespace msa {
namespace {
constexpr double nan = std::numeric_limits<double>::quiet_NaN();
double percentile(std::vector<double> x, double pct) {
  if (x.empty()) fail("Scrublet: no values for percentile");
  std::sort(x.begin(), x.end());
  const double at = pct / 100 * (x.size() - 1);
  const auto lo = static_cast<size_t>(std::floor(at)), hi = static_cast<size_t>(std::ceil(at));
  return x[lo] + (x[hi] - x[lo]) * (at - lo);
}
int round_even(double x) {
  const double f = std::floor(x), rem = x - f;
  return static_cast<int>(f + (rem > 0.5 || (rem == 0.5 && std::fmod(f, 2.0) != 0)));
}
std::vector<double> histogram(const std::vector<double>& x, int bins, std::vector<double>* centers) {
  const auto mm = std::minmax_element(x.begin(), x.end());
  double lo = *mm.first, hi = *mm.second;
  if (lo == hi) { lo -= .5; hi += .5; }
  const double step = (hi - lo) / bins;
  std::vector<double> h(bins), edges(bins + 1);
  for (int i = 0; i <= bins; ++i) edges[i] = lo + i * step;
  edges.back() = hi;
  centers->resize(bins);
  for (int i = 0; i < bins; ++i) (*centers)[i] = (edges[i] + edges[i+1]) / 2;
  for (double v : x) {
    int b = std::min(bins-1, static_cast<int>((v-lo)/(hi-lo)*bins));
    if (v < edges[b]) --b;
    if (b < bins-1 && v >= edges[b+1]) ++b;
    ++h[std::max(0,b)];
  }
  return h;
}
// One-dimensional Nelder-Mead with scipy.optimize.fmin's default simplex,
// coefficients, tolerances and evaluation/iteration limits.
template<class F> double fit_noise(F f) {
  double x[2] = {.1, 1.05*.1}, y[2] = {f(.1), f(1.05*.1)};
  int evaluations = 2;
  auto eval = [&](double z) { ++evaluations; return f(z); };
  for (int it = 1; it < 200 && evaluations < 200; ++it) {
    if (y[1] < y[0]) { std::swap(x[0],x[1]); std::swap(y[0],y[1]); }
    if (std::abs(x[1]-x[0]) <= 1e-4 && std::abs(y[1]-y[0]) <= 1e-4) break;
    const double xr = 2*x[0]-x[1], fr = eval(xr);
    if (fr < y[0]) {
      const double xe = 3*x[0]-2*x[1], fe = eval(xe);
      x[1] = fe < fr ? xe : xr; y[1] = std::min(fe,fr);
    } else {
      bool shrink = false;
      if (fr < y[1]) {
        const double xc = 1.5*x[0]-.5*x[1], fc = eval(xc);
        if (fc <= fr) { x[1]=xc; y[1]=fc; } else shrink=true;
      } else {
        const double xc = .5*x[0]+.5*x[1], fc=eval(xc);
        if (fc < y[1]) { x[1]=xc; y[1]=fc; } else shrink=true;
      }
      if (shrink) { x[1]=x[0]+.5*(x[1]-x[0]); y[1]=eval(x[1]); }
    }
  }
  return y[1] < y[0] ? x[1] : x[0];
}
std::vector<double> vscores(const std::vector<double>& mu, const std::vector<double>& var, Value& record) {
  std::vector<double> xx, yy, logff;
  for (size_t j=0;j<mu.size();++j) if (mu[j]>0) {
    const double ff=var[j]/mu[j];
    if (!(ff>0) || !std::isfinite(ff)) fail("Scrublet V-scores require positive finite dispersion in expressed genes");
    xx.push_back(std::log(mu[j])); yy.push_back(std::log(ff/mu[j])); logff.push_back(std::log(ff));
  }
  if (xx.empty()) fail("Scrublet: no expressed genes");
  const auto mm=std::minmax_element(xx.begin(),xx.end());
  const double dx=(*mm.second-*mm.first)/50, start=*mm.first+dx/2, stop=*mm.second-dx/2;
  std::vector<double> bx,by;double last=nan;
  for (int i=0;i<50;++i) {
    // numpy.linspace writes its final endpoint exactly. Recomputing it from the
    // step can include the maximum-mean gene in the last half-open bin and change
    // the fitted noise curve substantially.
    const double center=i==49?stop:start+i*((stop-start)/49);
    std::vector<double> values;
    for (size_t j=0;j<xx.size();++j) if (xx[j]>=center-dx/2 && xx[j]<center+dx/2) values.push_back(yy[j]);
    if (!values.empty()) last=percentile(values,.1);
    if (std::isfinite(last)) { bx.push_back(center);by.push_back(last); }
  }
  std::vector<double> centers;auto h=histogram(logff,200,&centers);
  const double c=std::max(1.,std::exp(centers[std::max_element(h.begin(),h.end())-h.begin()]));
  const double b=fit_noise([&](double b2) {
    double error=0;
    for (size_t i=0;i<bx.size();++i) {
      const double arg=c*std::exp(-bx[i])+b2;
      if (!(arg>0)) return std::numeric_limits<double>::infinity();
      error+=std::abs(std::log(arg)-by[i]);
    }
    return error;
  });
  const double a=c/(1+b)-1;
  std::vector<double> v(mu.size(),nan);
  for (size_t j=0;j<mu.size();++j) if (mu[j]>0) v[j]=(var[j]/mu[j])/((1+a)*(1+b)+b*mu[j]);
  record["vscore_fit_a"]=a;record["vscore_fit_b"]=b;record["vscore_fit_c"]=c;
  record["vscore_fit_curve_x"]=bx;record["vscore_fit_curve_y"]=by;
  return v;
}
struct SparseDouble {
  int64_t rows=0, cols=0;
  std::vector<int64_t> indptr;
  std::vector<int32_t> index;
  std::vector<double> values;
};
SparseDouble normalized(const CsrMatrix& x,const std::vector<double>& totals,double target) {
  SparseDouble out{x.n_rows,x.n_cols,x.indptr,x.indices,{}};out.values.resize(x.data.size());
  for (int64_t i=0;i<x.n_rows;++i) {
    if (!(totals[i]>0)) fail("Scrublet: cells must have positive total counts");
    const double factor=target/totals[i];
    for (int64_t k=x.indptr[i];k<x.indptr[i+1];++k) out.values[k]=x.data[k]*factor;
  }
  return out;
}
void stats(const SparseDouble& x,std::vector<double>& mean,std::vector<double>& var,int ddof) {
  mean.assign(x.cols,0);var.assign(x.cols,0);
  for (size_t k=0;k<x.values.size();++k) { mean[x.index[k]]+=x.values[k];var[x.index[k]]+=x.values[k]*x.values[k]; }
  for (int64_t j=0;j<x.cols;++j) {
    mean[j]/=x.rows;
    var[j]=(var[j]/x.rows-mean[j]*mean[j])*x.rows/(x.rows-ddof);
  }
}
DenseMatrix dense(const SparseDouble& x,const std::vector<double>* mean=nullptr,const std::vector<double>* sd=nullptr) {
  DenseMatrix d(x.rows,x.cols);
  for (int64_t i=0;i<x.rows;++i) {
    for (int64_t j=0;j<x.cols;++j) d.at(i,j)=mean ? -(*mean)[j] : 0;
    for (int64_t k=x.indptr[i];k<x.indptr[i+1];++k) d.at(i,x.index[k])+=x.values[k];
    if (sd) for (int64_t j=0;j<x.cols;++j) d.at(i,j)/=(*sd)[j];
  }
  return d;
}
DenseMatrix project(const SparseDouble& x,const DenseMatrix& v,const std::vector<double>& mean,const std::vector<double>& sd,int threads) {
  DenseMatrix out(x.rows,v.cols);std::vector<double> offset(v.cols);
  for (int64_t j=0;j<x.cols;++j) for (int c=0;c<v.cols;++c) offset[c]+=mean[j]/sd[j]*v.at(j,c);
#pragma omp parallel for num_threads(threads) schedule(static)
  for (int64_t i=0;i<x.rows;++i) {
    for (int c=0;c<v.cols;++c) out.at(i,c)=-offset[c];
    for (int64_t k=x.indptr[i];k<x.indptr[i+1];++k) {
      const auto j=x.index[k];const double value=x.values[k]/sd[j];
      for (int c=0;c<v.cols;++c) out.at(i,c)+=value*v.at(j,c);
    }
  }
  return out;
}
struct RandomEngine {
  using result_type=uint64_t;Rng rng;
  explicit RandomEngine(uint64_t seed):rng(seed) {}
  static constexpr result_type min(){return 0;}
  static constexpr result_type max(){return UINT64_MAX;}
  result_type operator()(){return rng.next();}
};
double otsu(const std::vector<double>& scores) {
  std::vector<double> centers;auto h=histogram(scores,256,&centers);double sum=0;
  for (size_t i=0;i<h.size();++i) sum+=i*h[i];
  double wb=0,sb=0,best=-1,result=centers.front();const double total=scores.size();
  for (size_t i=0;i<h.size();++i) {
    wb+=h[i];sb+=i*h[i];if (wb==0 || wb==total) continue;
    const double delta=sb/wb-(sum-sb)/(total-wb),between=wb*(total-wb)*delta*delta;
    if (between>best) { best=between;result=centers[i]; }
  }
  return result;
}
} // namespace

ScrubletRnaOptions scrublet_package_defaults() {
  ScrubletRnaOptions o;o.gene_selection="vscore";o.gene_filter="normalized";o.variance_ddof=0;
  o.neighbor_rounding="half-even";o.simulation_rounding="floor";
  o.score.threshold="minimum";o.threshold_fallback="none";return o;
}
void validate_scrublet_options(const ScrubletRnaOptions& o) {
  auto choice=[](const std::string& v,std::initializer_list<const char*> xs,const char* name) {
    for (auto x:xs) if (v==x) return;
    fail(std::string("invalid --doublet-")+name+": "+v);
  };
  choice(o.gene_selection,{"vst","vscore"},"gene-selection");choice(o.gene_filter,{"raw","normalized"},"gene-filter");
  choice(o.neighbor_rounding,{"half-even","half-away"},"neighbor-rounding");
  choice(o.simulation_rounding,{"floor","nearest"},"simulation-rounding");choice(o.threshold_fallback,{"none","otsu"},"threshold-fallback");
  if (!std::isfinite(o.min_counts)||o.min_counts<0||o.min_cells<1||!std::isfinite(o.variability_percentile)||o.variability_percentile<0||o.variability_percentile>100)
    fail("invalid Scrublet gene filter or variability percentile");
  if (!std::isfinite(o.normalization_total)||o.normalization_total<=0 || o.variance_ddof<0 || o.variance_ddof>1)
    fail("invalid Scrublet normalization total or variance ddof");
  if (!std::isfinite(o.umi_subsampling)||o.umi_subsampling<=0||o.umi_subsampling>1||!std::isfinite(o.stdev_doublet_rate)||o.stdev_doublet_rate<0)
    fail("invalid Scrublet UMI subsampling or rate standard deviation");
  if (!std::isfinite(o.score.sim_doublet_ratio)||o.score.sim_doublet_ratio<=0||!std::isfinite(o.score.expected_doublet_rate)||o.score.expected_doublet_rate<=0||o.score.expected_doublet_rate>=1)
    fail("invalid Scrublet simulation ratio or expected doublet rate");
  if (o.score.n_comps<1||o.score.n_features<1||o.score.threads<1||o.score.n_neighbors==0||o.score.n_neighbors< -1)
    fail("invalid Scrublet components, features, threads or neighbors");
  if (o.score.threshold!="auto"&&o.score.threshold!="gmm"&&o.score.threshold!="minimum") {
    char* end=nullptr;double d=std::strtod(o.score.threshold.c_str(),&end);
    if (end==o.score.threshold.c_str()||*end||!std::isfinite(d)||d<0||d>1) fail("invalid Scrublet threshold");
  }
}
Value scrublet_resolved_options(const ScrubletRnaOptions& o) {
  Value v=Value::dict();v["gene_selection"]=o.gene_selection;v["gene_filter"]=o.gene_filter;
  v["min_counts"]=o.min_counts;v["min_cells"]=o.min_cells;v["variability_percentile"]=o.variability_percentile;
  v["n_features"]=o.score.n_features;v["selection_normalization"]="observed mean total, using all input genes";
  v["normalization_total"]=o.normalization_total;v["normalization_denominator"]="all input genes, including genes excluded from PCA";
  v["log_transform"]=o.log_transform;v["log_base"]=10;v["mean_center"]=o.mean_center;v["normalize_variance"]=o.normalize_variance;
  v["variance_ddof"]=o.variance_ddof;v["n_comps"]=o.score.n_comps;v["n_neighbors"]=o.score.n_neighbors<0?Value("auto: 0.5*sqrt(n)"):Value(o.score.n_neighbors);
  v["neighbor_rounding"]=o.neighbor_rounding;v["neighbors"]="exact";v["distance_metric"]="euclidean";
  v["sim_doublet_ratio"]=o.score.sim_doublet_ratio;v["simulation_rounding"]=o.simulation_rounding;
  v["parent_sampling"]="independent uniform pairs with replacement; self pairs allowed";
  v["parent_combination"]="sum raw selected counts; carry full parent totals";v["synthetic_umi_subsampling"]=o.umi_subsampling;
  v["expected_doublet_rate"]=o.score.expected_doublet_rate;v["stdev_doublet_rate"]=o.stdev_doublet_rate;
  v["score"]="Scrublet Bayesian estimator";v["score_error"]="Scrublet propagated standard error";
  v["threshold_rule"]=o.score.threshold;v["threshold_fallback"]=o.threshold_fallback;v["threshold_comparison"]="strict greater than";
  v["pca_solver"]="IRLBA, convergence tolerance 1e-12";v["seed"]=o.score.seed;v["threads"]=o.score.threads;
  v["not_reproduced"]=std::vector<std::string>{"Random generator differs from NumPy; equal seeds do not give equal parent pairs or subsampling draws",
    "Exact Euclidean neighbors replace Scrublet's default approximate Annoy neighbors; distance ties may be ordered differently",
    "IRLBA replaces ARPACK; principal subspaces are compared numerically, not eigenvector signs",
    "ATAC-only embedding and flag-only handling remain suite-specific"};
  return v;
}

double scrublet_score_error(int nd,int k,double rho,double r,double sd) {
  const double q=(nd+1.)/(k+2.),se_q=std::sqrt(q*(1-q)/(k+3.)),den=1-rho-q*(1-rho-rho/r);
  return q*rho/r/(den*den)*std::sqrt(std::pow(se_q/q*(1-rho),2)+std::pow(sd/rho*(1-q),2));
}

double threshold_minimum_scrublet(const std::vector<double>& values,int nbins) {
  if (values.empty()||nbins<2) return nan;
  for (double x:values) if (!std::isfinite(x)) return nan;
  std::vector<double> centers;auto h=histogram(values,nbins,&centers);
  std::vector<float> hist(h.begin(),h.end()),smooth(nbins);
  std::vector<int> maxima;
  for (int it=0;it<10000;++it) {
    // scipy.ndimage.uniform_filter1d uses a double running sum and float32 output.
    double sum=2.*hist[0]+hist[1];
    for (int i=0;i<nbins;++i) {
      smooth[i]=static_cast<float>(sum/3.);
      sum-=hist[std::max(0,i-1)];sum+=hist[std::min(nbins-1,i+2)];
    }
    hist.swap(smooth);maxima.clear();int direction=1;
    for (int i=0;i<nbins-1;++i) {
      if (direction>0 && hist[i+1]<hist[i]) { direction=-1;maxima.push_back(i); }
      else if (direction<0 && hist[i+1]>hist[i]) direction=1;
    }
    if (maxima.size()<3) {
      if (maxima.size()!=2 || it==9999) return nan;
      int best=maxima[0];for (int i=best;i<=maxima[1];++i) if (hist[i]<hist[best]) best=i;
      return centers[best];
    }
  }
  return nan;
}

ScrubletResult scrublet_rna_configured(const CsrMatrix& counts,const ScrubletRnaOptions& o,ScrubletTrace* trace,
                                     const std::vector<std::pair<int64_t,int64_t>>* fixed_parents) {
  validate_scrublet_options(o);counts.validate("Scrublet counts");
  const int64_t n=counts.n_rows;const auto totals=row_sums(counts);
  if (n<=o.variance_ddof) fail("Scrublet: too few input cells");
  for (float x:counts.data) if (!std::isfinite(x)||x<0) fail("Scrublet requires finite nonnegative counts");
  const double target=std::accumulate(totals.begin(),totals.end(),0.)/n;
  auto init=normalized(counts,totals,target);
  std::vector<double> mu,var;stats(init,mu,var,0);
  std::vector<int64_t> expressed(counts.n_cols,o.min_counts==0?n:0),eligible,genes;
  if (o.min_counts>0) for (size_t k=0;k<counts.data.size();++k)
    if ((o.gene_filter=="normalized"?init.values[k]:counts.data[k])>=o.min_counts) ++expressed[counts.indices[k]];
  for (int64_t j=0;j<counts.n_cols;++j) if (expressed[j]>=o.min_cells) eligible.push_back(j);
  Value record=Value::dict();std::vector<double> v;
  if (o.gene_selection=="vscore") {
    v=vscores(mu,var,record);std::vector<double> positive;
    for (double x:v) if (x>0) positive.push_back(x);
    const double cutoff=percentile(positive,o.variability_percentile);record["vscore_cutoff"]=cutoff;
    for (auto j:eligible) if (v[j]>0 && v[j]>=cutoff) genes.push_back(j);
  } else {
    auto hv=hvg_vst(select_cols(counts,eligible),o.score.n_features);
    for (auto j:hv.selected) genes.push_back(eligible[j]);
    std::sort(genes.begin(),genes.end());
  }
  if (o.score.n_comps>=std::min<int64_t>(n,genes.size())) fail("Scrublet: n-comps must be smaller than both cells and selected genes (as ARPACK requires)");
  auto raw=select_cols(counts,genes);
  const double requested=o.score.sim_doublet_ratio*n;
  if (!std::isfinite(requested)||requested<1||requested>INT32_MAX-n) fail("Scrublet simulation size is out of range");
  const int64_t ns=fixed_parents?fixed_parents->size():(o.simulation_rounding=="floor"?static_cast<int64_t>(requested):std::lround(requested));
  if (ns<1) fail("Scrublet requires simulated cells");
  Rng rng(o.score.seed);std::vector<std::pair<int64_t,int64_t>> parents(ns);
  if (fixed_parents) parents=*fixed_parents;
  else for (auto& pair:parents) pair={static_cast<int64_t>(rng.below(n)),static_cast<int64_t>(rng.below(n))};
  SparseDouble sim;sim.rows=ns;sim.cols=genes.size();sim.indptr.push_back(0);
  std::vector<double> sim_totals(ns);RandomEngine thin(o.score.seed);
  for (int64_t i=0;i<ns;++i) {
    const auto [a,b]=parents[i];if (a<0||a>=n||b<0||b>=n) fail("Scrublet validation parent index out of range");
    int64_t ka=raw.indptr[a],kb=raw.indptr[b],ea=raw.indptr[a+1],eb=raw.indptr[b+1];double current=0;
    while (ka<ea||kb<eb) {
      const int ja=ka<ea?raw.indices[ka]:INT32_MAX,jb=kb<eb?raw.indices[kb]:INT32_MAX,j=std::min(ja,jb);
      double value=0;if (ja==j) value+=raw.data[ka++];if (jb==j) value+=raw.data[kb++];
      if (o.umi_subsampling<1) { std::binomial_distribution<int64_t> bin(static_cast<int64_t>(std::nearbyint(value)),o.umi_subsampling);value=bin(thin); }
      current+=value;if (value>0) { sim.index.push_back(j);sim.values.push_back(value); }
    }
    sim_totals[i]=totals[a]+totals[b];
    if (o.umi_subsampling<1) {
      // Match Scrublet's subsample_counts, including its remaining-total draw.
      std::binomial_distribution<int64_t> bin(static_cast<int64_t>(std::nearbyint(sim_totals[i]-current)),o.umi_subsampling);
      sim_totals[i]=current+bin(thin);
    }
    if (!(sim_totals[i]>0)) fail("Scrublet simulated cell has zero total counts after subsampling");
    sim.indptr.push_back(sim.values.size());
    for (int64_t k=sim.indptr[i];k<sim.indptr[i+1];++k) sim.values[k]*=o.normalization_total/sim_totals[i];
  }
  auto obs=normalized(raw,totals,o.normalization_total);
  if (trace) { trace->genes=genes;trace->expression_filter=eligible;trace->v_scores=v;trace->parents=parents;
    trace->normalized_obs=dense(obs);trace->normalized_sim=dense(sim); }
  if (o.log_transform) { for (auto& x:obs.values) x=std::log10(1+x);for (auto& x:sim.values) x=std::log10(1+x); }
  stats(obs,mu,var,o.variance_ddof);std::vector<double> center(mu),sd(mu.size(),1);
  for (size_t j=0;j<mu.size();++j) {
    if (o.normalize_variance) { if (!(var[j]>0)) fail("Scrublet selected a gene with zero variance");sd[j]=std::sqrt(var[j]); }
    if (!o.mean_center) center[j]=0;
  }
  std::vector<double> offset=center;
  for(size_t j=0;j<offset.size();++j) offset[j]/=sd[j];
  const auto op=numerics::sparse_operator(n,obs.cols,obs.indptr.data(),obs.index.data(),nullptr,obs.values.data(),&sd,&offset);
  numerics::SvdOptions options;options.seed=o.score.seed;options.tolerance=1e-12;options.threads=o.score.threads;
  auto svd=numerics::truncated_svd(op,o.score.n_comps,options);
  if(!svd.converged) fail("Scrublet PCA did not converge");
  auto obs_pc=project(obs,svd.V,center,sd,o.score.threads),sim_pc=project(sim,svd.V,center,sd,o.score.threads);
  const int neighbors=o.score.n_neighbors>0?o.score.n_neighbors:(o.neighbor_rounding=="half-even"?round_even(.5*std::sqrt(n)):std::lround(.5*std::sqrt(n)));
  const double ratio=static_cast<double>(ns)/n;
  const double adjusted=neighbors*(1+ratio);
  if (!std::isfinite(adjusted)||adjusted>INT32_MAX-1) fail("Scrublet adjusted neighbor count is out of range");
  const int k=o.neighbor_rounding=="half-even"?round_even(adjusted):std::lround(adjusted);
  if (k<1||k>=n+ns) fail("Scrublet adjusted neighbor count must be between one and total cells minus one");
  DenseMatrix all(n+ns,obs_pc.cols);std::copy(obs_pc.values.begin(),obs_pc.values.end(),all.values.begin());
  std::copy(sim_pc.values.begin(),sim_pc.values.end(),all.values.begin()+obs_pc.values.size());
  auto nn=knn(all,k,KnnMethod::Exact,o.score.threads);
  ScrubletResult r;r.score.resize(n);r.score_sim.resize(ns);r.error.resize(n);r.error_sim.resize(ns);
  for (int64_t i=0;i<n+ns;++i) {
    int nd=0;for (int j=0;j<nn.k;++j) nd+=nn.index[i*nn.k+j]>=n;
    const double score=scrublet_score(nd,k,o.score.expected_doublet_rate,ratio),error=scrublet_score_error(nd,k,o.score.expected_doublet_rate,ratio,o.stdev_doublet_rate);
    if (i<n) { r.score[i]=score;r.error[i]=error; } else { r.score_sim[i-n]=score;r.error_sim[i-n]=error; }
  }
  if (trace) { trace->gene_mean=mu;trace->gene_sd=sd;trace->scaled_obs=dense(obs,&center,&sd);trace->scaled_sim=dense(sim,&center,&sd);
    trace->pcs_obs=obs_pc;trace->pcs_sim=sim_pc;trace->neighbors=nn; }
  r.threshold_minimum_rule=threshold_minimum_scrublet(r.score_sim);
  if (!std::isfinite(r.threshold_minimum_rule)&&o.threshold_fallback=="otsu") r.threshold_minimum_rule=otsu(r.score_sim);
  r.threshold=r.threshold_minimum_rule;r.threshold_method="minimum";r.probability.assign(n,nan);
  if (o.score.threshold=="gmm"||o.score.threshold=="auto") {
    const auto g=fit_gmm2(r.score_sim);const double lo=g.mean[1-g.high()],hi=*std::max_element(r.score_sim.begin(),r.score_sim.end());
    r.threshold_gmm_rule=hi;
    for (int i=0;i<=20000;++i) { double x=lo+(hi-lo)*i/20000.;if (g.posterior_high(x)>=.5) { r.threshold_gmm_rule=x;break; } }
    const double separation=std::sqrt(2.)*std::abs(g.mean[1]-g.mean[0])/std::sqrt(g.var[0]+g.var[1]);
    if (o.score.threshold=="gmm"||separation>=2) { r.threshold=r.threshold_gmm_rule;r.threshold_method="gmm"; }
    for (int64_t i=0;i<n;++i) r.probability[i]=r.score[i]>=lo?g.posterior_high(r.score[i]):0;
    if (o.score.threshold=="auto") {
      const double obs_above=std::count_if(r.score.begin(),r.score.end(),[&](double x){return x>r.threshold;});
      const double sim_above=std::count_if(r.score_sim.begin(),r.score_sim.end(),[&](double x){return x>r.threshold;});
      if (sim_above>0&&obs_above/n/(sim_above/ns)>2*o.score.expected_doublet_rate) { r.threshold=std::numeric_limits<double>::infinity();r.threshold_method="auto: implausible-rate guard"; }
    }
  } else if (o.score.threshold!="minimum") { r.threshold=std::stod(o.score.threshold);r.threshold_method="fixed"; }
  const bool available=!std::isnan(r.threshold);r.predicted.assign(n,false);r.call_available.assign(n,available);r.z_score.assign(n,nan);
  for (int64_t i=0;i<n;++i) if (available) { r.predicted[i]=r.score[i]>r.threshold;r.z_score[i]=(r.score[i]-r.threshold)/r.error[i]; }
  const int64_t called=std::count(r.predicted.begin(),r.predicted.end(),true);
  r.detected_rate=available?static_cast<double>(called)/n:nan;
  r.record=record;r.record["method"]="configurable Scrublet RNA";r.record["package_version"]="0.2.3";
  r.record["resolved"]=scrublet_resolved_options(o);r.record["n_genes"]=static_cast<int64_t>(genes.size());r.record["n_simulated"]=ns;
  r.record["n_neighbors"]=neighbors;r.record["k_adjusted"]=k;r.record["sim_doublet_ratio_actual"]=ratio;r.record["threshold"]=r.threshold;
  r.record["threshold_method"]=r.threshold_method;r.record["calls_available"]=available;r.record["n_predicted_doublets"]=available?Value(called):Value();
  r.record["detected_rate"]=r.detected_rate;r.record["seed"]=o.score.seed;r.record["pca_converged"]=svd.converged;
  const double fraction=available?std::count_if(r.score_sim.begin(),r.score_sim.end(),[&](double x){return x>r.threshold;})/static_cast<double>(ns):nan;
  r.record["detectable_doublet_fraction"]=fraction;r.record["overall_doublet_rate"]=fraction>0?r.detected_rate/fraction:nan;
  if (!available) r.record["warning"]="Automatic threshold unavailable; scores retained, cells unclassified, no doublet removal";
  return r;
}
} // namespace msa
