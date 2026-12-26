// One-dimensional LOESS in initial gene order; numerical primitives from
// scikit-misc 0.5.2 (BSD-3-Clause, additional AT&T permissive notice).
#include "loess_local.hpp"
#include <vector>
#include <algorithm>
#include <numeric>
#include <queue>
#include "msa/common.hpp"
#include "msa/normalize.hpp"
#include <cmath>
#include <stdexcept>
#include <limits>
namespace msa {
std::vector<double> loess_fit_seurat_order(const std::vector<double>& x,const std::vector<double>& y,double span,LoessRunTie tie){
 if(x.size()!=y.size()) fail("LOESS predictor/response size mismatch");
 if(x.size()<4) return y;
 int n=x.size(),nf=std::min(n,std::max(3,int(std::floor(n*span)))); double rcond=1; int sing=0;
 std::vector<double> xs=x;std::sort(xs.begin(),xs.end());if(xs.front()==xs.back()) return std::vector<double>(n,std::accumulate(y.begin(),y.end(),0.)/n);double pad=.005*(xs.back()-xs.front());std::vector<double> knots{xs.front()-pad,xs.back()+pad};
 std::queue<std::pair<size_t,size_t>> pending;pending.emplace(0,n);const size_t leaf=std::max<size_t>(1,std::floor(n*span*.2));
 while(!pending.empty()){
  auto [lo,hi]=pending.front();pending.pop();if(hi-lo<=leaf||xs[lo]==xs[hi-1])continue;size_t mid=(lo+hi-1)/2;
  if(xs[mid]==xs[mid+1]){size_t left=mid,right=mid+1;while(left>lo&&xs[left-1]==xs[mid])--left;while(right<hi&&xs[right]==xs[mid])++right;if(left==lo)mid=right-1;else if(right==hi)mid=left-1;else mid=(tie==LoessRunTie::Upper?mid-left+1<right-mid-1:mid-left+1<=right-mid-1)?left-1:right-1;}
  if(mid+1>=hi)continue;
  if(std::find(knots.begin(),knots.end(),xs[mid])==knots.end())knots.push_back(xs[mid]);
  pending.emplace(lo,mid+1);pending.emplace(mid+1,hi);
 }
 std::vector<int> psi(n);for(int i=0;i<n;++i)psi[i]=i+1;std::vector<std::pair<double,std::pair<double,double>>> vertices;
 for(double q:knots){
  double coef[2];loess_quadratic_local(q,x,y,nf,span,psi,rcond,sing,coef);if(!std::isfinite(coef[0])||!std::isfinite(coef[1])) fail("Seurat-order LOESS produced a nonfinite local fit");vertices.push_back({q,{coef[0],coef[1]}});
 }

 std::sort(vertices.begin(),vertices.end());std::vector<double> result(n);
 for(int i=0;i<n;++i){auto it=std::upper_bound(vertices.begin(),vertices.end(),x[i],[](double a,const auto& b){return a<b.first;});size_t hi=it-vertices.begin(),lo=hi-1;double width=vertices[hi].first-vertices[lo].first,h=(x[i]-vertices[lo].first)/width;
  const double phi0=(1-h)*(1-h)*(1+2*h),phi1=h*h*(3-2*h),psi0=h*((1-h)*(1-h)),psi1=h*h*(h-1);
  result[i]=phi0*vertices[lo].second.first+phi1*vertices[hi].second.first+(psi0*vertices[lo].second.second+psi1*vertices[hi].second.second)*width;
 }
 return result;
}
}
