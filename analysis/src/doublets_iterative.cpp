#include "msa/doublets_iterative.hpp"
#include "msa/common.hpp"
#include "msa/graph.hpp"
#include "msa/reduce.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <tuple>
#ifdef MSA_WITH_XGBOOST
#include <xgboost/c_api.h>
#endif

namespace msa {
namespace {
void check_scores(const std::vector<double>& scores) {
  if (scores.empty()) fail("empty doublet scores");
  for (double x : scores) if (!std::isfinite(x) || x < 0 || x > 1) fail("invalid doublet score");
}
}

DoubletThreshold doublet_threshold(const std::vector<double>& observed, const std::vector<double>& simulated,
                                   double rate, double uncertainty, double identifiable,
                                   const std::vector<bool>& observed_training) {
  check_scores(observed); check_scores(simulated);
  if (!std::isfinite(rate) || rate <= 0 || rate >= 1 || !std::isfinite(uncertainty) || uncertainty < 0 ||
      !std::isfinite(identifiable) || identifiable < 0 || identifiable > 1) fail("invalid doublet-rate interval");
  auto obs = observed, sim = simulated;
  if(!observed_training.empty() && observed_training.size()!=observed.size())fail("doublet training mask length mismatch");
  std::vector<double> negatives;
  for(size_t i=0;i<observed.size();++i)if(observed_training.empty() || observed_training[i])negatives.push_back(observed[i]);
  if(negatives.empty())fail("doublet threshold requires real training cells");
  std::sort(negatives.begin(),negatives.end());
  std::sort(obs.begin(),obs.end()); std::sort(sim.begin(),sim.end());
  std::vector<double> cutoffs{0,1};
  cutoffs.insert(cutoffs.end(),obs.begin(),obs.end()); cutoffs.insert(cutoffs.end(),sim.begin(),sim.end());
  std::sort(cutoffs.begin(),cutoffs.end()); cutoffs.erase(std::unique(cutoffs.begin(),cutoffs.end()),cutoffs.end());
  DoubletThreshold best;
  best.objective = std::numeric_limits<double>::infinity();
  best.n_training_real = negatives.size();
  best.expected_low = std::max(0.,rate-uncertainty)*identifiable;
  best.expected_high = std::min(1.,rate+uncertainty)*identifiable;
  const double center = (best.expected_low+best.expected_high)/2;
  size_t no = 0, ns = 0, nn = 0;
  for (double t : cutoffs) {
    while (no < obs.size() && obs[no] <= t) ++no;
    while (ns < sim.size() && sim[ns] <= t) ++ns;
    while (nn < negatives.size() && negatives[nn] <= t) ++nn;
    const double called = 1.-static_cast<double>(no)/obs.size();
    const double fnr = static_cast<double>(ns)/sim.size();
    const double fpr = 1.-static_cast<double>(nn)/negatives.size();
    double deviation = 0;
    if (called < best.expected_low) deviation = (best.expected_low-called)/std::max(center,1./obs.size());
    if (called > best.expected_high) deviation = (called-best.expected_high)/std::max(center,1./obs.size());
    const double cost = fnr + fpr + deviation*deviation;
    // Ties prefer fewer calls. A cutoff denotes strictly greater-than calls.
    if (cost <= best.objective) {
      best.value=t;best.objective=cost;best.false_negative=fnr;best.false_positive=fpr;best.called_fraction=called;best.relative_deviation=deviation;
    }
  }
  return best;
}

std::vector<double> doublet_bootstrap_scores(const std::vector<double>& density,
                                            const std::vector<double>& coexpression,int64_t n_real) {
  check_scores(density);
  if(density.size()!=coexpression.size() || n_real<1 || n_real>=static_cast<int64_t>(density.size()))
    fail("invalid doublet bootstrap dimensions");
  for(double x:coexpression)if(!std::isfinite(x) || x<0)fail("invalid doublet coexpression score");
  std::vector<double> reference(coexpression.begin(),coexpression.begin()+n_real);
  std::sort(reference.begin(),reference.end());
  if(reference.front()==reference.back())return density;
  std::vector<double> scores(density.size());
  for(size_t i=0;i<scores.size();++i) {
    const double rank=double(std::upper_bound(reference.begin(),reference.end(),coexpression[i])-reference.begin())/n_real;
    scores[i]=(density[i]+rank)*.5;
  }
  return scores;
}

bool iterative_doublets_enabled() {
#ifdef MSA_WITH_XGBOOST
  return true;
#else
  return false;
#endif
}
namespace {
const char kNoXgboost[]="iterative-xgb requires a build with native XGBoost (MSA_WITH_XGBOOST), which this build "
                        "lacks; select --doublets scrublet or --doublets none";
}
void require_iterative_doublets() { if (!iterative_doublets_enabled()) fail(kNoXgboost); }

// A row is kept when any stored value is not zero, so a row with an invalid value still reaches
// the count checks of the scoring.
std::vector<int64_t> iterative_doublet_rows(const CsrMatrix& counts) {
  counts.validate("iterative doublets");
  std::vector<int64_t> rows;
  for(int64_t i=0;i<counts.n_rows;++i)
    for(int64_t q=counts.indptr[i];q<counts.indptr[i+1];++q)if(counts.data[q]!=0){rows.push_back(i);break;}
  return rows;
}

#ifdef MSA_WITH_XGBOOST
namespace {
void xgb_check(int status) { if (status) fail(std::string("XGBoost: ")+XGBGetLastError()); }
struct MatrixHandle {
  DMatrixHandle h = nullptr;
  ~MatrixHandle() { if (h) XGDMatrixFree(h); }
  MatrixHandle() = default;
  MatrixHandle(const MatrixHandle&) = delete;
  MatrixHandle& operator=(const MatrixHandle&) = delete;
};
struct Booster {
  BoosterHandle h = nullptr;
  ~Booster() { if (h) XGBoosterFree(h); }
  Booster() = default;
  Booster(const Booster&) = delete;
  Booster& operator=(const Booster&) = delete;
  void init(DMatrixHandle train, uint64_t seed) {
    xgb_check(XGBoosterCreate(&train,1,&h));
    auto param = [&](const char* name, const std::string& value) { xgb_check(XGBoosterSetParam(h,name,value.c_str())); };
    param("objective","binary:logistic");param("tree_method","hist");param("max_depth","4");
    param("eta","0.3");param("subsample","1");param("colsample_bytree","1");
    param("nthread","1");param("seed",std::to_string(seed & 0x7fffffff));
    param("min_child_weight","1");param("lambda","1");param("verbosity","0");
  }
  std::vector<double> predict(DMatrixHandle data, unsigned rounds=0) const {
    bst_ulong length=0;const float* values=nullptr;
    xgb_check(XGBoosterPredict(h,data,0,rounds,0,&length,&values));
    return std::vector<double>(values,values+length);
  }
};
void slice(DMatrixHandle all, const std::vector<int>& rows, MatrixHandle& result) {
  xgb_check(XGDMatrixSliceDMatrix(all,rows.data(),rows.size(),&result.h));
}
double log_loss(const std::vector<double>& scores,const std::vector<int>& rows,int64_t nreal) {
  double loss=0;
  for(size_t i=0;i<rows.size();++i) {
    double p=std::clamp(scores[i],1e-7,1.-1e-7);
    loss-=rows[i]>=nreal ? std::log(p) : std::log1p(-p);
  }
  return loss/rows.size();
}
void shuffle(std::vector<int>& rows,Rng& rng) {
  for(size_t i=rows.size();i>1;--i) std::swap(rows[i-1],rows[rng.below(i)]);
}
struct Fit { std::vector<double> scores; Value record; };
Fit classify(DMatrixHandle all, const std::vector<bool>& use, int64_t nreal,int max_rounds,uint64_t seed,bool cross_fit) {
  std::vector<int> negative,positive;
  for(int i=0;i<static_cast<int>(use.size());++i) if(use[i]) (i<nreal?negative:positive).push_back(i);
  if(negative.size()<6 || positive.size()<6) fail("too few usable real/artificial cells for doublet classifier");
  Rng rng(seed);shuffle(negative,rng);shuffle(positive,rng);
  std::vector<int> fold(use.size(),-1);
  for(size_t i=0;i<negative.size();++i) fold[negative[i]]=i%3;
  for(size_t i=0;i<positive.size();++i) fold[positive[i]]=i%3;
  std::vector<int> train_rows[3],valid_rows[3],all_rows;
  for(int i=0;i<static_cast<int>(use.size());++i) if(use[i]) {
    all_rows.push_back(i);
    for(int f=0;f<3;++f) (fold[i]==f?valid_rows[f]:train_rows[f]).push_back(i);
  }
  MatrixHandle train[3],valid[3]; Booster boosters[3];
  for(int f=0;f<3;++f) {
    slice(all,train_rows[f],train[f]);slice(all,valid_rows[f],valid[f]);
    boosters[f].init(train[f].h,seed);
  }
  std::vector<double> means,sds;
  int best=0;
  for(int r=0;r<max_rounds;++r) {
    double losses[3],mean=0;
    for(int f=0;f<3;++f) {
      xgb_check(XGBoosterUpdateOneIter(boosters[f].h,r,train[f].h));
      losses[f]=log_loss(boosters[f].predict(valid[f].h),valid_rows[f],nreal);mean+=losses[f]/3;
    }
    double variance=0;for(double x:losses) variance+=(x-mean)*(x-mean)/2;
    means.push_back(mean);sds.push_back(std::sqrt(variance));
    if(mean<means[best]) best=r;
    if(r-best>=15) break;
  }
  int chosen=0;while(chosen<best && means[chosen]>means[best]+.25*sds[best]) ++chosen;
  MatrixHandle final_train;slice(all,all_rows,final_train);
  Booster final;final.init(final_train.h,seed);
  for(int r=0;r<=chosen;++r) xgb_check(XGBoosterUpdateOneIter(final.h,r,final_train.h));
  Fit out;out.scores=final.predict(all);
  if(cross_fit) {
    // Do not score a nominal real-cell negative with the model trained on that
    // cell's potentially incorrect label. Excluded cells are already out of
    // training, so their full-model predictions above remain valid.
    for(int f=0;f<3;++f) {
      auto held_out=boosters[f].predict(valid[f].h,chosen+1);
      for(size_t i=0;i<valid_rows[f].size();++i)out.scores[valid_rows[f][i]]=held_out[i];
    }
  }
  out.record["n_training_real"]=static_cast<int64_t>(negative.size());
  out.record["n_training_simulated"]=static_cast<int64_t>(positive.size());
  out.record["boosting_rounds"]=chosen+1;out.record["cv_best_round"]=best+1;
  out.record["cv_logloss_mean"]=means;out.record["cv_logloss_sd"]=sds;
  return out;
}

// std::poisson_distribution uses the native generator; no R/NumPy RNG emulation.
struct UniformEngine {
  using result_type=uint64_t;
  Rng rng;
  explicit UniformEngine(uint64_t seed):rng(seed){}
  static constexpr result_type min(){return 0;}
  static constexpr result_type max(){return UINT64_MAX;}
  result_type operator()(){return rng.next();}
};

std::vector<double> coexpression_surprise(const CsrMatrix& selected,int64_t nreal,Value& record) {
  // Native variant: rare co-detection relative to marginal independence. Derive
  // pair weights from REAL cells only; evaluate the same pairs on all cells.
  auto by_gene=transpose(selected);
  const int words=(nreal+63)/64;
  std::vector<std::pair<double,int>> candidates;
  for(int j=0;j<selected.n_cols;++j) {
    int detected=0;
    for(int64_t q=by_gene.indptr[j];q<by_gene.indptr[j+1];++q) if(by_gene.indices[q]<nreal && by_gene.data[q]>0) ++detected;
    const double p=static_cast<double>(detected)/nreal;
    if(p>=.05 && p<=.95) candidates.emplace_back(-p*(1-p),j);
  }
  std::sort(candidates.begin(),candidates.end());if(candidates.size()>500)candidates.resize(500);
  std::vector<std::vector<uint64_t>> bits(candidates.size(),std::vector<uint64_t>(words));
  std::vector<int> npos(candidates.size());
  for(size_t g=0;g<candidates.size();++g) {
    int j=candidates[g].second;
    for(int64_t q=by_gene.indptr[j];q<by_gene.indptr[j+1];++q) {
      int i=by_gene.indices[q];if(i<nreal && by_gene.data[q]>0){bits[g][i/64]|=uint64_t{1}<<(i%64);++npos[g];}
    }
  }
  std::vector<std::tuple<double,int,int>> pairs;
  for(size_t a=0;a<candidates.size();++a) for(size_t b=a+1;b<candidates.size();++b) {
    int both=0;for(int w=0;w<words;++w)both+=__builtin_popcountll(bits[a][w]&bits[b][w]);
    double expected=static_cast<double>(npos[a])*npos[b]/nreal;
    double weight=std::log((expected+1)/(both+1));
    if(weight>0)pairs.emplace_back(-weight,candidates[a].second,candidates[b].second);
  }
  std::sort(pairs.begin(),pairs.end());if(pairs.size()>1000)pairs.resize(1000);
  std::vector<double> result(selected.n_rows);
  for(const auto& pair:pairs) {
    auto [negative_weight,a,b]=pair;
    auto x=by_gene.indptr[a],y=by_gene.indptr[b];
    while(x<by_gene.indptr[a+1] && y<by_gene.indptr[b+1]) {
      int i=by_gene.indices[x],j=by_gene.indices[y];
      if(i==j){if(by_gene.data[x]>0 && by_gene.data[y]>0)result[i]-=negative_weight;++x;++y;}
      else if(i<j)++x;else ++y;
    }
  }
  record["method"]="sum log((expected co-detection+1)/(observed co-detection+1)) for co-detected pairs; native variant";
  record["gene_selection"]="at most 500 selected genes with real-cell detection in [0.05,0.95], ranked by p*(1-p)";
  record["pair_selection"]="up to 1000 largest positive weights; real cells only; deterministic ties";
  record["n_pairs"]=static_cast<int64_t>(pairs.size());
  return result;
}
Value threshold_record(const DoubletThreshold& t) {
  Value v;
  v["threshold"]=t.value;v["objective"]=t.objective;v["simulated_false_negative_fraction"]=t.false_negative;
  v["training_real_false_positive_fraction"]=t.false_positive;v["n_training_real"]=t.n_training_real;
  v["observed_called_fraction"]=t.called_fraction;v["expected_heterotypic_low"]=t.expected_low;
  v["expected_heterotypic_high"]=t.expected_high;v["relative_rate_deviation"]=t.relative_deviation;
  return v;
}
}  // namespace
#endif

static IterativeDoubletResult iterative_doublets_single(const CsrMatrix& counts,const IterativeDoubletOptions& o) {
#ifndef MSA_WITH_XGBOOST
  fail(kNoXgboost);
#else
  counts.validate("iterative doublets");
  if(counts.n_rows<100 || counts.n_cols<3)fail("iterative-xgb requires at least 100 cells and three genes per capture");
  if(!std::isfinite(o.expected_rate)||o.expected_rate<=0||o.expected_rate>=1||!std::isfinite(o.rate_uncertainty)||
     !std::isfinite(o.sim_ratio)||o.sim_ratio<=0||o.sim_ratio>10||o.n_features<3||o.n_comps<2||o.iterations<1||o.iterations>10||
     o.max_rounds<1||o.max_rounds>1000||o.threads<1||!std::isfinite(o.fixed_threshold)||o.fixed_threshold>1)
    fail("invalid iterative doublet options");
  for(float v:counts.data)if(!std::isfinite(v)||v<0||std::floor(v)!=v)fail("iterative-xgb requires finite nonnegative integer counts");
  const int64_t n=counts.n_rows,ns=std::max<int64_t>(1500,std::llround(n*o.sim_ratio)),nt=n+ns;
  if(nt>std::numeric_limits<int>::max())fail("too many cells for native classifier indices");
  auto totals=row_sums(counts),gene_totals=col_sums(counts);
  for(double t:totals)if(t<=0)fail("iterative-xgb requires positive GEX depth per cell");
  IterativeDoubletResult out;auto& rec=out.record;
  Timer elapsed;
  std::vector<int64_t> order(counts.n_cols);std::iota(order.begin(),order.end(),0);
  std::stable_sort(order.begin(),order.end(),[&](int64_t a,int64_t b){return gene_totals[a]>gene_totals[b];});
  while(!order.empty() && gene_totals[order.back()]<=0)order.pop_back();
  if(order.size()>static_cast<size_t>(o.n_features))order.resize(o.n_features);
  if(order.size()<3)fail("fewer than three expressed genes");
  std::sort(order.begin(),order.end());out.selected_features=order;
  CsrMatrix observed=select_cols(counts,order),sim=CsrMatrix::zeros(ns,order.size());
  totals=row_sums(observed);
  for(double t:totals)if(t<=0)fail("cell has zero depth among selected doublet genes");
  std::vector<double> depth(nt),detected(nt),above_two(nt);
  std::copy(totals.begin(),totals.end(),depth.begin());
  for(int64_t i=0;i<n;++i)for(int64_t q=observed.indptr[i];q<observed.indptr[i+1];++q) {
    detected[i]+=observed.data[q]>0;above_two[i]+=observed.data[q]>2;
  }
  auto sorted=totals;std::sort(sorted.begin(),sorted.end());
  auto quantile=[&](double q){double p=q*(n-1);int64_t lo=std::floor(p),hi=std::ceil(p);return sorted[lo]+(p-lo)*(sorted[hi]-sorted[lo]);};
  const double lo=quantile(.05),hi=quantile(.95);
  std::vector<int64_t> parents;for(int64_t i=0;i<n;++i)if(totals[i]>=lo && totals[i]<=hi)parents.push_back(i);
  if(parents.size()<2)fail("too few parents in central library-size range");
  UniformEngine random(derive_seed(o.seed,"artificial_doublets"));
  out.parent_a.resize(ns);out.parent_b.resize(ns);out.poisson_resampled.resize(ns);
  for(int64_t s=0;s<ns;++s) {
    int64_t ai=random.rng.below(parents.size()),bi=random.rng.below(parents.size()-1);if(bi>=ai)++bi;
    const int64_t a=parents[ai],b=parents[bi];out.parent_a[s]=a;out.parent_b[s]=b;
    const bool resample=random.rng.uniform()<.25;out.poisson_resampled[s]=resample;
    int64_t x=observed.indptr[a],y=observed.indptr[b];
    while(x<observed.indptr[a+1] || y<observed.indptr[b+1]) {
      int j=std::min(x<observed.indptr[a+1]?observed.indices[x]:INT32_MAX,y<observed.indptr[b+1]?observed.indices[y]:INT32_MAX);
      double value=0;
      if(x<observed.indptr[a+1] && observed.indices[x]==j)value+=observed.data[x++];
      if(y<observed.indptr[b+1] && observed.indices[y]==j)value+=observed.data[y++];
      if(resample && value>0)value=std::poisson_distribution<int64_t>(value*.5)(random);
      if(value>0){depth[n+s]+=value;++detected[n+s];above_two[n+s]+=value>2;sim.indices.push_back(j);sim.data.push_back(value);}
    }
    if(depth[n+s]<=0)fail("artificial doublet has zero depth; input too sparse");
    sim.indptr[s+1]=sim.nnz();
  }
  CsrMatrix all=vstack({&observed,&sim});observed=CsrMatrix{};sim=CsrMatrix{};
  Value co_record;auto coexpression=coexpression_surprise(all,n,co_record);rec["coexpression"]=co_record;
  const double target=std::accumulate(totals.begin(),totals.end(),0.)/n;
  for(int64_t i=0;i<nt;++i)for(int64_t q=all.indptr[i];q<all.indptr[i+1];++q)all.data[q]=std::log1p(all.data[q]*target/depth[i]);
  PcaOptions pc;pc.n_comps=std::min<int64_t>(o.n_comps,std::min(all.n_cols-1,nt-1));pc.center=true;pc.scale=false;
  pc.seed=derive_seed(o.seed,"joint_pca");pc.threads=o.threads;
  Embedding embedding=pca(all,pc);all=CsrMatrix{};
  rec["pca"]=embedding.record;rec["preprocessing_seconds"]=elapsed.seconds();elapsed.reset();
  std::vector<int> ks{3,10,15,20,25,50,static_cast<int>(std::lround(std::sqrt(n/2.)))};
  for(auto& k:ks)k=std::min<int64_t>(k,nt-1);
  std::sort(ks.begin(),ks.end());
  ks.erase(std::unique(ks.begin(),ks.end()),ks.end());
  auto neighbors=knn(embedding.cells,ks.back(),KnnMethod::Exact,o.threads);
  for(int k:ks)out.predictor_names.push_back("sim_fraction_k"+std::to_string(k));
  out.predictor_names.push_back("weighted_sim_fraction_k"+std::to_string(ks.back()));
  for(const auto& name:{"nearest_distance","log_selected_library_size","log_detected_selected_genes","log_genes_above_two","coexpression_surprise"})out.predictor_names.push_back(name);
  const int npc=std::min<int64_t>(19,embedding.cells.cols);
  for(int j=0;j<npc;++j)out.predictor_names.push_back("PC"+std::to_string(j+1));
  out.predictors=DenseMatrix(nt,out.predictor_names.size());
  std::vector<double> bootstrap_density(nt);
  for(int64_t i=0;i<nt;++i) {
    int seen=0,column=0,next=0;double weights=0,sim_weight=0;
    for(int k=0;k<neighbors.k;++k) {
      auto off=i*neighbors.k+k;const bool artificial=neighbors.index[off]>=n;
      const double d=neighbors.dist[off],w=1./std::max(d,1e-8);
      seen+=artificial;weights+=w;sim_weight+=artificial?w:0;
      if(k+1==ks[next]) {
        out.predictors.at(i,column++)=static_cast<double>(seen)/(k+1);
        ++next;
      }
    }
    bootstrap_density[i]=static_cast<double>(seen)/neighbors.k;
    out.predictors.at(i,column++)=sim_weight/weights;
    out.predictors.at(i,column++)=neighbors.dist[i*neighbors.k];
    out.predictors.at(i,column++)=std::log1p(depth[i]);out.predictors.at(i,column++)=std::log1p(detected[i]);
    out.predictors.at(i,column++)=std::log1p(above_two[i]);
    out.predictors.at(i,column++)=coexpression[i];
    for(int j=0;j<npc;++j)out.predictors.at(i,column++)=embedding.cells.at(i,j);
  }
  rec["neighbor_method"]=neighbors.method;rec["feature_seconds"]=elapsed.seconds();elapsed.reset();
  neighbors=KnnResult{};embedding=Embedding{};
  std::vector<float> design(out.predictors.values.begin(),out.predictors.values.end()),labels(nt);
  std::fill(labels.begin()+n,labels.end(),1.f);
  MatrixHandle matrix;
  xgb_check(XGDMatrixCreateFromMat_omp(design.data(),nt,out.predictors.cols,std::numeric_limits<float>::quiet_NaN(),&matrix.h,1));
  xgb_check(XGDMatrixSetFloatInfo(matrix.h,"label",labels.data(),labels.size()));
  design.clear();design.shrink_to_fit();
  std::vector<bool> use(nt,true);DoubletThreshold threshold;
  const double uncertainty=o.rate_uncertainty<0?.4*o.expected_rate:o.rate_uncertainty;
  if(o.bootstrap) {
    const auto scores=doublet_bootstrap_scores(bootstrap_density,coexpression,n);
    std::vector<double> real(scores.begin(),scores.begin()+n),artificial(scores.begin()+n,scores.end());
    int64_t identifiable=0;for(double s:artificial)identifiable+=s>=.25;
    const auto initial=doublet_threshold(real,artificial,o.expected_rate,uncertainty,double(identifiable)/ns);
    int64_t excluded_real=0,excluded_sim=0;
    for(int64_t i=0;i<nt;++i){use[i]=i<n?scores[i]<=initial.value:scores[i]>=.25;if(!use[i]){if(i<n)++excluded_real;else ++excluded_sim;}}
    rec["bootstrap"]["method"]="mean of largest-k artificial fraction and real-cell coexpression ECDF; density alone when real coexpression is constant";
    rec["bootstrap"]["threshold_selection"]=threshold_record(initial);
    rec["bootstrap"]["excluded_real"]=excluded_real;rec["bootstrap"]["excluded_simulated"]=excluded_sim;
  }
  rec["bootstrap_enabled"]=o.bootstrap;
  for(int iteration=0;iteration<o.iterations;++iteration) {
    auto fit=classify(matrix.h,use,n,o.max_rounds,derive_seed(o.seed,"classifier_"+std::to_string(iteration)),o.cross_fit_scores);
    out.score.assign(fit.scores.begin(),fit.scores.begin()+n);out.score_sim.assign(fit.scores.begin()+n,fit.scores.end());
    int64_t identifiable=0;for(double s:out.score_sim)identifiable+=s>=.25;
    const double fraction=static_cast<double>(identifiable)/ns;
    out.training_real.assign(use.begin(),use.begin()+n);
    threshold=doublet_threshold(out.score,out.score_sim,o.expected_rate,uncertainty,fraction,out.training_real);
    fit.record["threshold_selection"]=threshold_record(threshold);fit.record["identifiable_simulated_fraction"]=fraction;
    int64_t excluded_real=0,excluded_sim=0;
    for(int64_t i=0;i<nt;++i) {
      use[i]=i<n?fit.scores[i]<=threshold.value:fit.scores[i]>=.25;
      if(!use[i]){if(i<n)++excluded_real;else ++excluded_sim;}
    }
    fit.record["excluded_real_next_pass"]=excluded_real;fit.record["excluded_simulated_next_pass"]=excluded_sim;
    rec["passes"][std::to_string(iteration+1)]=fit.record;
  }
  const double cutoff=o.fixed_threshold<0?threshold.value:o.fixed_threshold;
  out.predicted.resize(n);int64_t called=0;
  for(int64_t i=0;i<n;++i){out.predicted[i]=out.score[i]>cutoff;called+=out.predicted[i];}
  rec["method"]="iterative-xgb: independent published-method implementation, not the scDblFinder R package";
  rec["specification"]="NATIVE_GEX_DOUBLETS_20260927 revision 5";
  rec["cross_fit_scores"]=o.cross_fit_scores;
  rec["iterations"]=o.iterations;rec["max_rounds"]=o.max_rounds;
  rec["seed"]=o.seed;rec["threads"]=o.threads;rec["xgboost_threads"]=1;
  rec["xgboost_revision"]=MSA_XGBOOST_REVISION;rec["xgboost_version"]="1.7.6";
  rec["n_real"]=n;rec["n_simulated"]=ns;rec["n_features"]=static_cast<int64_t>(order.size());rec["n_pcs"]=pc.n_comps;
  rec["selected_gene_indices"]=order;rec["predictor_names"]=out.predictor_names;
  rec["normalization"]="log1p(count * mean real selected-gene library size / selected-gene library size), joint centered unscaled PCA";
  rec["normalization_target"]=target;rec["parent_depth_low"]=lo;rec["parent_depth_high"]=hi;
  rec["simulation"]="distinct random central-depth parents; 75% sums, 25% Poisson half-sums; native xoshiro256** RNG";
  rec["threshold"]=cutoff;rec["threshold_rule"]=o.fixed_threshold<0?"simulated FNR + remaining-training-real FPR + squared relative rate deviation":"explicit fixed threshold";
  rec["expected_rate"]=o.expected_rate;rec["rate_uncertainty"]=uncertainty;
  rec["threshold_selection"]=threshold_record(threshold);rec["n_predicted_doublets"]=called;
  rec["called_fraction"]=static_cast<double>(called)/n;rec["training_seconds"]=elapsed.seconds();
  rec["score_interpretation"]="classifier output; not a calibrated biological doublet probability";
  return out;
#endif
}

// Several runs: run 1 keeps the given seed, so it is the single run; later runs take seeds derived
// from that seed and the run number. The per-cell scores are averaged in run order and the
// threshold rule is applied once: to the averaged real-cell scores, the artificial-doublet scores
// of every run, and the real cells that most runs kept as training negatives in their last pass.
IterativeDoubletResult iterative_doublets(const CsrMatrix& counts,const IterativeDoubletOptions& o) {
  if(o.runs<1||o.runs>kMaxIterativeDoubletRuns)
    fail("iterative-xgb runs must be between 1 and "+std::to_string(kMaxIterativeDoubletRuns));
  if(o.runs==1)return iterative_doublets_single(counts,o);
#ifndef MSA_WITH_XGBOOST
  fail(kNoXgboost);
#else
  const int64_t n=counts.n_rows;
  static const char* const per_run_keys[]={"seed","pca","preprocessing_seconds","feature_seconds","bootstrap","passes",
    "threshold","threshold_selection","n_predicted_doublets","called_fraction","training_seconds"};
  auto per_run_key=[&](const std::string& key){return std::find(std::begin(per_run_keys),std::end(per_run_keys),key)!=std::end(per_run_keys);};
  IterativeDoubletResult out;Value rec,per_run;
  std::vector<double> sum(n,0.),simulated;std::vector<int> trained(n,0);std::vector<uint64_t> seeds;
  for(int run=1;run<=o.runs;++run) {
    IterativeDoubletOptions one=o;one.runs=1;
    for(int attempt=0;run>1;++attempt) {  // a derived seed never repeats an earlier run's
      one.seed=derive_seed(o.seed,"iterative_xgb_run_"+std::to_string(run)+(attempt?"_"+std::to_string(attempt):""));
      if(std::find(seeds.begin(),seeds.end(),one.seed)==seeds.end())break;
    }
    seeds.push_back(one.seed);
    auto r=iterative_doublets_single(counts,one);
    for(int64_t i=0;i<n;++i){sum[i]+=r.score[i];trained[i]+=r.training_real[i];}
    simulated.insert(simulated.end(),r.score_sim.begin(),r.score_sim.end());
    Value mine;
    for(const auto& item:r.record.items()) {
      if(per_run_key(item.first))mine[item.first]=item.second;
      else if(run==1)rec[item.first]=item.second;
    }
    per_run[std::to_string(run)]=mine;
    if(run==1)out=std::move(r);
  }
  for(int64_t i=0;i<n;++i)out.score[i]=sum[i]/o.runs;
  std::vector<bool> training(n);
  for(int64_t i=0;i<n;++i)training[i]=2*trained[i]>o.runs;
  int64_t identifiable=0;for(double s:simulated)identifiable+=s>=.25;
  const double fraction=static_cast<double>(identifiable)/simulated.size();
  const double uncertainty=o.rate_uncertainty<0?.4*o.expected_rate:o.rate_uncertainty;
  const auto threshold=doublet_threshold(out.score,simulated,o.expected_rate,uncertainty,fraction,training);
  const double cutoff=o.fixed_threshold<0?threshold.value:o.fixed_threshold;
  int64_t called=0;
  for(int64_t i=0;i<n;++i){out.predicted[i]=out.score[i]>cutoff;called+=out.predicted[i];}
  rec["seed"]=o.seed;
  rec["runs"]["n_runs"]=o.runs;
  rec["runs"]["score"]="arithmetic mean over runs of each cell's classifier score";
  rec["runs"]["seed_rule"]="run 1: the seed; run k > 1: derived from the seed and k";
  rec["runs"]["threshold_inputs"]="averaged real-cell scores; artificial-doublet scores of every run; real cells in the last-pass training set of more than half of the runs";
  rec["runs"]["identifiable_simulated_fraction"]=fraction;
  rec["runs"]["per_run"]=per_run;
  rec["threshold"]=cutoff;rec["threshold_selection"]=threshold_record(threshold);
  rec["n_predicted_doublets"]=called;rec["called_fraction"]=static_cast<double>(called)/n;
  out.record=rec;
  return out;
#endif
}
}  // namespace msa
