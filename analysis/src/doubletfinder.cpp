// DoubletFinder 2.0.6 procedure (CC0), with R-compatible sampling.
// Package commit and license declaration are recorded in THIRD_PARTY_LICENSES.md.
#include "msa/doubletfinder.hpp"
#include "msa/doubletfinder_rng.hpp"
#include "doubletfinder_neighbors.hpp"
#include "msa/common.hpp"
#include "msa/numerics.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>

namespace msa {
std::vector<int32_t> doubletfinder_annotations(const DenseMatrix&,int,double,uint64_t,int,int,int,bool);
namespace {
int even(double x) {
  if(!std::isfinite(x) || x<0 || x>std::numeric_limits<int>::max()-1.)
    fail("DoubletFinder rounded size is outside supported integer range");
  const double f=std::floor(x), d=x-f;
  return static_cast<int>(f+(d>.5 || (d==.5 && std::fmod(f,2.)!=0)));
}
using Pair=std::pair<int64_t,int64_t>;
std::vector<Pair> parents(int64_t n, double pn, DoubletFinderRng& rng) {
  const int nd=even(n/(1-pn)-n);
  std::vector<Pair> p(nd);
  for(auto& x:p) x.first=rng.below(n);
  for(auto& x:p) x.second=rng.below(n);
  return p;
}
CsrMatrix augment(const CsrMatrix& x,const std::vector<Pair>& p) {
  CsrMatrix out;out.n_rows=x.n_rows+p.size();out.n_cols=x.n_cols;
  // Reserve before copying the observed cells. A merged row cannot have more
  // entries than the two parent rows together, or than the number of genes.
  // This avoids growing and recopying both sparse arrays for each simulation.
  size_t capacity=x.data.size();
  const size_t limit=std::min(out.indices.max_size(),out.data.max_size());
  for(auto [a,b]:p) {
    if(a<0 || b<0 || a>=x.n_rows || b>=x.n_rows) fail("DoubletFinder parent index out of range");
    const size_t extra=std::min<int64_t>(x.n_cols,(x.indptr[a+1]-x.indptr[a])+(x.indptr[b+1]-x.indptr[b]));
    if(extra>limit-capacity) fail("DoubletFinder artificial matrix is too large");
    capacity+=extra;
  }
  out.indptr.reserve(out.n_rows+1);out.indices.reserve(capacity);out.data.reserve(capacity);
  out.indptr.insert(out.indptr.end(),x.indptr.begin(),x.indptr.end());
  out.indices.insert(out.indices.end(),x.indices.begin(),x.indices.end());
  out.data.insert(out.data.end(),x.data.begin(),x.data.end());
  for(auto [a,b]:p) {
    int64_t i=x.indptr[a],j=x.indptr[b];
    while(i<x.indptr[a+1] || j<x.indptr[b+1]) {
      int32_t col;
      double v=0;
      if(j==x.indptr[b+1] || (i<x.indptr[a+1] && x.indices[i]<x.indices[j])) {col=x.indices[i];v=x.data[i++];}
      else if(i==x.indptr[a+1] || x.indices[j]<x.indices[i]) {col=x.indices[j];v=x.data[j++];}
      else {col=x.indices[i];v=double(x.data[i++])+x.data[j++];}
      if(v!=0) {out.indices.push_back(col);out.data.push_back(v/2);}
    }
    out.indptr.push_back(out.data.size());
  }
  return out;
}
DoubletFinderStep preprocess(const CsrMatrix& x,const DoubletFinderOptions& o,
    const std::vector<int64_t>* fixed_features=nullptr,bool diagnostics=false) {
  DoubletFinderStep out;
  // DoubletFinder passes the original ScaleData feature list to every merged
  // PCA. Recomputed merged HVGs are unused. Retain that calculation only for
  // the validation trace, so it can be compared with the package explicitly.
  // The variable-gene fit is the one the run stage uses under --rna-hvg-fit interpolated
  // (normalize.cpp). The caller keeps the cut it was released with for a run of equal means
  // centred on a cell's median, so its calls do not change; R cuts after such a run.
  if(!fixed_features || diagnostics) {out.hvg=hvg_vst_seurat(x,o.n_features,o.loess_span,o.loess_cut_after_run?LoessRunTie::Upper:LoessRunTie::Lower,o.seurat_loess_order);out.features=out.hvg.selected;}
  out.scaled_features=fixed_features?*fixed_features:out.features;
  const int64_t n=x.n_rows,g=out.scaled_features.size();
  if(n<=o.n_comps || g<=o.n_comps) fail("DoubletFinder needs more cells and variable genes than PCs");
  std::vector<int32_t> pos(x.n_cols,-1);
  for(int64_t j=0;j<g;++j) pos[out.scaled_features[j]]=j;
  auto totals=row_sums(x);
  DenseMatrix mat(n,g);
  for(int64_t i=0;i<n;++i) {
    if(!(totals[i]>0)) fail("DoubletFinder requires positive library totals");
    for(int64_t k=x.indptr[i];k<x.indptr[i+1];++k)
      if(pos[x.indices[k]]>=0) mat.at(i,pos[x.indices[k]])=std::log1p(double(x.data[k])/totals[i]*o.normalization_total);
  }
#pragma omp parallel for num_threads(o.threads) schedule(static)
  for(int64_t j=0;j<g;++j) {
    if(o.seurat_sparse_scale) {
      // Seurat 5.3.0 FastSparseRowScale (MIT; notice in licenses/chromVAR-Seurat-MIT.txt).
      // Keep cell order and the sparse summation order even in this dense workspace.
      double mean=0,ss=0;int64_t nonzero=0;
      for(int64_t i=0;i<n;++i) if(mat.at(i,j)!=0) {mean+=mat.at(i,j);++nonzero;}
      mean/=n;
      if(o.scale) {
        for(int64_t i=0;i<n;++i) if(mat.at(i,j)!=0) {
          const double v=o.center?mat.at(i,j)-mean:mat.at(i,j);ss+=v*v;
        }
        if(o.center) ss+=mean*mean*(n-nonzero);
      }
      if(!o.center) mean=0;
      const double sd=o.scale?std::sqrt(ss/(n-1)):1;
      for(int64_t i=0;i<n;++i) mat.at(i,j)=sd>0?std::min((mat.at(i,j)-mean)/sd,o.scale_max):0;
    } else {
      double mean=0;
      if(o.center) {for(int64_t i=0;i<n;++i) mean+=mat.at(i,j);mean/=n;}
      double ss=0;
      for(int64_t i=0;i<n;++i) {mat.at(i,j)-=mean;ss+=mat.at(i,j)*mat.at(i,j);}
      const double sd=o.scale?std::sqrt(ss/(n-1)):1;
      for(int64_t i=0;i<n;++i) mat.at(i,j)=sd>0?std::min(mat.at(i,j)/sd,o.scale_max):0;
    }
  }
  if(diagnostics) {
    out.scaled=DenseMatrix(n,g);
    for(int64_t j=0;j<g;++j) for(int64_t i=0;i<n;++i) out.scaled.at(i,j)=mat.at(i,j);
  }
  // Seurat PrepDR omits constant scaled genes from PCA. They remain in the
  // ScaleData export and original feature list. A sweep subset can lose a
  // rare gene that was variable in the full observed data.
  std::vector<int64_t> nonconstant;
  for(int64_t j=0;j<g;++j) {
    double lo=mat.at(0,j),hi=lo;
    for(int64_t i=1;i<n;++i) {lo=std::min(lo,mat.at(i,j));hi=std::max(hi,mat.at(i,j));}
    if(hi>lo) nonconstant.push_back(j);
  }
  out.pca_features=nonconstant.size();
  if(out.pca_features<=o.n_comps) fail("DoubletFinder needs more nonconstant scaled genes than PCs");
  if(out.pca_features<g) {
    DenseMatrix kept(n,out.pca_features);
    for(int j=0;j<out.pca_features;++j) for(int64_t i=0;i<n;++i) kept.at(i,j)=mat.at(i,nonconstant[j]);
    mat=std::move(kept);
  }
  numerics::SvdOptions svopt;svopt.seed=o.seed;svopt.tolerance=o.pca_tolerance;svopt.threads=o.threads;
  if(o.pca_extra_work>0) svopt.extra_work=o.pca_extra_work;
  DoubletFinderRng pca_rng(o.seed);svopt.initial.resize(mat.cols);
  for(double& value:svopt.initial) value=pca_rng.normal();
  auto sv=numerics::truncated_svd(numerics::dense_operator(mat,o.threads),o.n_comps,svopt);
  if(!sv.converged) fail("DoubletFinder PCA did not converge");
  out.pcs=DenseMatrix(n,o.n_comps);
  for(int64_t i=0;i<n;++i) {
    for(int c=0;c<o.n_comps;++c) out.pcs.at(i,c)=sv.U.at(i,c)*sv.D[c];
  }
  return out;
}
DenseMatrix pann(const DenseMatrix& pcs,int64_t nreal,const std::vector<double>& pk,int threads) {
  DenseMatrix out(nreal,pk.size());std::vector<int> ks;
  for(double p:pk) {
    const int k=even(pcs.rows*p);
    if(k<1 || k>=pcs.rows) fail("DoubletFinder pK gives an invalid neighborhood size");
    ks.push_back(k);
  }
  const int maxk=*std::max_element(ks.begin(),ks.end());
#pragma omp parallel num_threads(threads)
  {
    // Each worker overwrites every distance and prefix entry for its next cell.
    // Keep the scratch storage across rows instead of allocating it per cell.
    std::vector<std::pair<double,int32_t>> d(pcs.rows);
    std::vector<int> prefix(maxk+1);
#pragma omp for schedule(dynamic,8)
    for(int64_t i=0;i<nreal;++i) {
      for(int64_t j=0;j<pcs.rows;++j) {
        double dist=0;
        for(int c=0;c<pcs.cols;++c) {const double delta=pcs.at(i,c)-pcs.at(j,c);dist+=delta*delta;}
        d[j]={dist,static_cast<int32_t>(j)};
      }
      detail::doubletfinder_nearest_prefix(d,maxk+1);
      // Match order(distance)[2:(k+1)], including index-order resolution of ties.
      for(int k=1;k<=maxk;++k) prefix[k]=prefix[k-1]+(d[k].second>=nreal);
      for(size_t p=0;p<pk.size();++p) out.at(i,p)=double(prefix[ks[p]])/ks[p];
    }
  }
  return out;
}
double homotypic(const std::vector<int32_t>& labels) {
  std::map<int32_t,int64_t> sizes;for(auto l:labels) ++sizes[l];
  double ans=0;for(const auto& p:sizes) {double f=double(p.second)/labels.size();ans+=f*f;}
  return ans;
}
} // namespace

void validate_doubletfinder_options(const DoubletFinderOptions& o) {
  auto finite=[](double x){return std::isfinite(x);};
  if(o.seed>2147483647u) fail("DoubletFinder R-compatible seed must be in [0, 2147483647]");
  if(o.n_features<2 || o.n_comps<1 || o.threads<1 || o.sweep_cells<4 || o.cluster_k<2 || o.cluster_k>10000 || o.cluster_starts<1 || o.cluster_iterations<1 ||
      !finite(o.loess_span) || o.loess_span<=0 || o.loess_span>1 || !finite(o.pca_tolerance) || o.pca_tolerance<=0 || o.pca_tolerance>=1 ||
      !finite(o.normalization_total) || o.normalization_total<=0 || !finite(o.scale_max) || o.scale_max<=0 ||
      !finite(o.pN) || o.pN<=0 || o.pN>=1 || !finite(o.pK) || (o.pK!=-1 && (o.pK<=0 || o.pK>=1)) ||
      !finite(o.expected_rate) || (o.expected_rate!=-1 && (o.expected_rate<=0 || o.expected_rate>=1)) ||
      !finite(o.homotypic_proportion) || o.homotypic_proportion < -1 || o.homotypic_proportion>1 ||
      (o.homotypic_proportion<0 && o.homotypic_proportion!=-1) || o.expected_count < -1 ||
      !finite(o.cluster_resolution) || o.cluster_resolution<=0 || o.sweep_pN.size()<2 || o.sweep_pK.empty())
    fail("invalid DoubletFinder options");
  for(auto* grid:{&o.sweep_pN,&o.sweep_pK}) {
    double previous=0;for(double p:*grid) {if(!finite(p)||p<=previous||p>=1) fail("DoubletFinder grids must increase strictly within (0,1)");previous=p;}
  }
}
Value doubletfinder_resolved_options(const DoubletFinderOptions& o) {
  Value v=Value::dict();v["package"]="DoubletFinder 2.0.6";
  v["package_commit"]="1b244d8f0d54b4b1cb4365639931bbb16f01e1cd";v["license"]="CC0";
  v["n_features"]=o.n_features;v["n_comps"]=o.n_comps;v["normalization_total"]=o.normalization_total;
  v["pca_tolerance"]=o.pca_tolerance;
  // Recorded when set; without them the record is that of earlier builds.
  if(o.loess_cut_after_run) v["loess_cut"]="after a run of equal means at the median of a cell of the interpolation tree (R's loess)";
  if(o.pca_extra_work>0) v["pca_extra_work"]=o.pca_extra_work;
  if(o.annotation_annoy) v["annotation_neighbors"]="Annoy, 50 trees, its default search size, single precision (the search of Seurat's FindNeighbors at its defaults); the SNN, its pruning and the Louvain clustering are those of annotation_method";
  if(o.seurat_loess_order) v["loess_arithmetic"]="Initial gene order, distance partition order, column equilibration, classical QR/SVD and Hermite interpolation (Seurat 5.3.0 order)";
  if(o.seurat_sparse_scale) v["scale_arithmetic"]="Seurat 5.3.0 sparse nonzero sums in cell order, analytic zero contribution";
  v["gene_selection"]="vst";v["loess_span"]=o.loess_span;v["scale_max"]=o.scale_max;
  v["center"]=o.center;v["scale"]=o.scale;v["scale_ddof"]=1;v["scale_clip"]="upper only";
  v["preprocessing_fit"]="merged real and artificial cells";v["artificial_counts"]="arithmetic mean of two raw-count parents, with replacement";
  v["scaling_features"]="original observed-cell variable features, retained for each merged PCA";
  v["unused_merged_variable_features"]="not recomputed in production; retained by validation trace only";
  v["pN"]=o.pN;v["pK"]=o.pK==-1?Value("sweep"):Value(o.pK);
  v["sweep_pN"]=o.sweep_pN;v["sweep_pK"]=o.sweep_pK;v["sweep_max_cells"]=o.sweep_cells;
  v["expected_rate"]=o.expected_rate<0?Value("0.008 per 1000 input cells"):Value(o.expected_rate);
  v["expected_count_override"]=o.expected_count;v["homotypic"]=o.homotypic;
  v["homotypic_proportion_override"]=o.homotypic_proportion;
  v["cluster_k"]=o.cluster_k;v["cluster_resolution"]=o.cluster_resolution;
  v["cluster_starts"]=o.cluster_starts;v["cluster_iterations"]=o.cluster_iterations;
  v["annotation_method"]="Seurat 5.3.0 MIT Louvain on exact Euclidean SNN; prune 1/15";
  v["neighbors"]="exact Euclidean; skip first sorted point; index-order distance ties";
  v["pK_selection"]="first finite maximum of mean BC / sample variance BC";
  v["call_rule"]="top expected count, descending pANN, input-order ties";
  v["runs"]=1;v["seed"]=o.seed;v["threads"]=o.threads;
  v["rng"]="R-compatible Mersenne-Twister / Inversion / Rejection";
  v["normal_quantile"]="Boost.Math inverse normal; R-compatible uniform draws and consumption, numerical rather than bitwise qnorm agreement";
  v["parent_stream_policy"]="reset after each sweep PCA and advance one inversion normal per retained PCA gene; reset before final parents";
  v["pca_initialization"]="R-compatible inversion-normal vector in original feature order";
  v["not_reproduced"]=std::vector<std::string>{"R qnorm last-place rounding; Boost.Math inverse normal used","R IRLBA iteration path and exceptional random restarts; native solver converges to its recorded tolerance","R loess floating-point path; numerically tied feature scores can select different genes at the cutoff"};
  return v;
}

double doubletfinder_bimodality(const std::vector<double>& s) {
  const double n=s.size();if(n<=3) return std::numeric_limits<double>::quiet_NaN();
  const double mean=std::accumulate(s.begin(),s.end(),0.)/n;
  double ss=0;for(double x:s) {if(!std::isfinite(x)) fail("nonfinite DoubletFinder score");ss+=(x-mean)*(x-mean);}
  if(ss==0) return std::numeric_limits<double>::quiet_NaN();
  // KernSmooth's normal-kernel bkde: 401 linear bins, canonical normal
  // bandwidth factor, four-bandwidth support, then linear interpolation.
  const double pi=std::acos(-1.),h=std::pow(1/(4*pi),.1)*std::pow(243/(35*n),.2)*std::sqrt(ss/(n-1));
  const auto mm=std::minmax_element(s.begin(),s.end());
  const double a=*mm.first-4*h,b=*mm.second+4*h,step=(b-a)/400;
  std::vector<double> hist(401),density(401);
  for(double x:s) {const double at=(x-a)/step;const int j=std::floor(at);const double f=at-j;hist[j]+=1-f;hist[j+1]+=f;}
  const int L=std::min(401,int(std::floor(4*h/step)));
  std::vector<double> kernel(L+1);double norm=0;
  for(int j=0;j<=L;++j) {kernel[j]=std::exp(-.5*std::pow(j*step/h,2));norm+=kernel[j]*(j?2:1);}
  for(int j=0;j<=400;++j) for(int i=std::max(0,j-L);i<=std::min(400,j+L);++i)
    density[j]+=hist[i]*kernel[std::abs(i-j)]/(norm*step*n);
  std::vector<double> y(s.size());double m=0;
  for(size_t i=0;i<s.size();++i) {
    const double x=i+1==s.size()?*mm.second:*mm.first+double(i)*(*mm.second-*mm.first)/(n-1);
    const double pos=(x-a)/step;const int j=std::floor(pos);
    y[i]=density[j]+(pos-j)*(density[j+1]-density[j]);m+=y[i];
  }
  m/=n;double m2=0,m3=0,m4=0;
  for(double x:y) {const double d=x-m,d2=d*d;m2+=d2;m3+=d2*d;m4+=d2*d2;}
  m2/=n;m3/=n;m4/=n;if(!(m2>0)) return std::numeric_limits<double>::quiet_NaN();
  const double skew=m3/std::pow(m2,1.5)*std::sqrt(n*(n-1))/(n-2);
  const double excess=m4/(m2*m2)-3;
  const double kurt=(n-1)*((n+1)*excess-3*(n-1))/((n-2)*(n-3))+3;
  return (skew*skew+1)/(kurt+3*(n-1)*(n-1)/((n-2)*(n-3)));
}
std::vector<bool> doubletfinder_calls(const std::vector<double>& s,int expected) {
  if(expected<0 || expected>static_cast<int>(s.size())) fail("DoubletFinder expected count outside input size");
  std::vector<size_t> idx(s.size());std::iota(idx.begin(),idx.end(),0);
  for(double v:s) if(!std::isfinite(v)||v<0||v>1) fail("DoubletFinder pANN outside [0,1]");
  std::stable_sort(idx.begin(),idx.end(),[&](size_t a,size_t b){return s[a]>s[b];});
  std::vector<bool> calls(s.size(),false);for(int j=0;j<expected;++j) calls[idx[j]]=true;return calls;
}
DoubletFinderResult doubletfinder(const CsrMatrix& x,const DoubletFinderOptions& o,
    DoubletFinderTrace* trace,const DoubletFinderFixed* fixed) {
  validate_doubletfinder_options(o);if(x.n_rows<=o.n_comps+2) fail("DoubletFinder: too few cells");
  for(float v:x.data) if(!std::isfinite(v)||v<0) fail("DoubletFinder requires nonnegative finite counts");
  DoubletFinderResult r;DoubletFinderRng rng(o.seed);r.record=doubletfinder_resolved_options(o);
  const auto* reference_features=fixed && !fixed->scaling_features.empty()?&fixed->scaling_features:nullptr;
  if(reference_features) {
    std::vector<bool> seen(x.n_cols);
    for(auto j:*reference_features) {
      if(j<0 || j>=x.n_cols || seen[j]) fail("invalid fixed DoubletFinder scaling features");
      seen[j]=true;
    }
    r.record["validation_reference_scaling_features"]=true;
  }
  auto initial=preprocess(x,o,reference_features,trace!=nullptr);
  const auto original_features=initial.scaled_features;
  if(o.homotypic) {
    if(o.homotypic_proportion>=0) r.homotypic_proportion=o.homotypic_proportion;
    else if(fixed && !fixed->annotations.empty()) {
      if(fixed->annotations.size()!=static_cast<size_t>(x.n_rows)) fail("DoubletFinder annotation length mismatch");
      r.homotypic_proportion=homotypic(fixed->annotations);
    } else {
      initial.annotations=doubletfinder_annotations(initial.pcs,o.cluster_k,o.cluster_resolution,o.seed,o.threads,o.cluster_starts,o.cluster_iterations,o.annotation_annoy);
      r.homotypic_proportion=homotypic(initial.annotations);
      r.annotations=initial.annotations;
    }
  }
  r.features=initial.features;
  if(trace) trace->initial=std::move(initial);
  else initial=DoubletFinderStep{};
  r.n_expected=o.expected_count>=0?o.expected_count:even((o.expected_rate>=0?o.expected_rate:.008*x.n_rows/1000)*x.n_rows);
  if(r.n_expected>x.n_rows) fail("DoubletFinder loading rule exceeds cell count; specify --doublet-rate");
  r.n_adjusted=even(r.n_expected*(1-r.homotypic_proportion));
  r.pK=o.pK;
  if(o.pK<0) {
    std::vector<int64_t> subset(x.n_rows);std::iota(subset.begin(),subset.end(),0);
    if(fixed && !fixed->sweep_subset.empty()) subset=fixed->sweep_subset;
    else if(x.n_rows>o.sweep_cells) {
      subset=rng.sample_without_replacement(x.n_rows,o.sweep_cells);
    }
    std::vector<bool> seen(x.n_rows);for(auto i:subset) {if(i<0||i>=x.n_rows||seen[i]) fail("invalid DoubletFinder sweep subset");seen[i]=true;}
    auto sampled=select_rows(x,subset);
    std::vector<double> pk;
    const int mincells=even(x.n_rows/(1-o.sweep_pN.front())-x.n_rows);
    for(double k:o.sweep_pK) if(even(k*mincells)>=1) pk.push_back(k);
    if(pk.empty()) fail("DoubletFinder sweep grid has no usable pK");
    if(fixed && !fixed->sweep_parents.empty() && fixed->sweep_parents.size()!=o.sweep_pN.size()) fail("missing DoubletFinder sweep parents");
    std::vector<std::vector<double>> bc(pk.size());
    for(auto& values:bc) values.reserve(o.sweep_pN.size());
    std::vector<double> scores(sampled.n_rows);
    Value sweep=Value::dict();
    for(size_t p=0;p<o.sweep_pN.size();++p) {
      auto pairs=fixed && !fixed->sweep_parents.empty()?fixed->sweep_parents[p]:parents(sampled.n_rows,o.sweep_pN[p],rng);
      auto merged=augment(sampled,pairs);auto step=preprocess(merged,o,&original_features,trace!=nullptr);step.parents=std::move(pairs);
      // Public-API checks show that RunPCA resets R's global RNG and consumes
      // one initial normal draw per retained PCA gene. Preserve that control
      // flow and the same stream: later pN sweeps share parent-draw prefixes.
      rng=DoubletFinderRng(o.seed);for(int j=0;j<step.pca_features;++j) rng.normal();
      step.scores=pann(step.pcs,sampled.n_rows,pk,o.threads);
      for(size_t j=0;j<pk.size();++j) {
        for(int64_t i=0;i<sampled.n_rows;++i) scores[i]=step.scores.at(i,j);
        const double b=doubletfinder_bimodality(scores);bc[j].push_back(b);
        Value row=Value::dict();row["pN"]=o.sweep_pN[p];row["pK"]=pk[j];row["BCreal"]=b;sweep[std::to_string(p)+"_"+std::to_string(j)]=row;
      }
      if(trace) trace->sweep.push_back(std::move(step));
    }
    Value grid=Value::dict();double best=-std::numeric_limits<double>::infinity();
    for(size_t j=0;j<pk.size();++j) {
      const auto& values=bc[j];const double mean=std::accumulate(values.begin(),values.end(),0.)/values.size();
      double var=0;for(double b:values) var+=(b-mean)*(b-mean);var/=values.size()-1;
      const double metric=mean/var;Value row=Value::dict();row["pK"]=pk[j];row["MeanBC"]=mean;row["VarBC"]=var;row["BCmetric"]=metric;grid[std::to_string(j)]=row;
      if(std::isfinite(metric) && metric>best) {best=metric;r.pK=pk[j];}
    }
    if(r.pK<0) fail("DoubletFinder sweep has no finite BCmetric");
    r.record["sweep_statistics"]=sweep;r.record["pK_selection"]=grid;
    r.record["sweep_cells"]=sampled.n_rows;if(trace) trace->sweep_subset=std::move(subset);
  }
  DoubletFinderRng final_rng(o.seed);
  auto pairs=fixed && !fixed->final_parents.empty()?fixed->final_parents:parents(x.n_rows,o.pN,final_rng);
  auto merged=augment(x,pairs);auto final=preprocess(merged,o,&original_features,trace!=nullptr);final.parents=std::move(pairs);
  final.scores=pann(final.pcs,x.n_rows,{r.pK},o.threads);
  if(trace) r.score=final.scores.values;
  else r.score=std::move(final.scores.values);
  r.predicted=doubletfinder_calls(r.score,r.n_adjusted);
  if(trace) trace->final=std::move(final);
  r.record["selected_pK"]=r.pK;r.record["homotypic_proportion"]=r.homotypic_proportion;
  r.record["n_expected"]=r.n_expected;r.record["n_expected_adjusted"]=r.n_adjusted;
  r.record["n_cells"]=x.n_rows;r.record["n_predicted_doublets"]=r.n_adjusted;
  return r;
}
} // namespace msa
