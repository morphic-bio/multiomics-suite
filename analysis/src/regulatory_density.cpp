// R singleton density through public numerical outputs, without R source.
// The fixed convolution retains the observed FFT rounding; translated grids
// and linear interpolation retain near-tie ordering in sample.int weights.
#include "msa/regulatory_rng.hpp"
#include "msa/common.hpp"
#include "msa/signac_density_kernel.hpp"
#include <cmath>
#include <algorithm>
namespace msa {
double signac_singleton_density_weight(double query,double value) {
  if(!std::isfinite(query)||!std::isfinite(value))fail("nonfinite matching value");
  double from=query-3,to=query+3,lo=from-4,hi=to+4;
  if(value<from||value>to)return 1e-4;
  const std::array<double,512>* kernel=nullptr;
  for(const auto& state:signac_density_kernels)
    if(state.width==hi-lo && state.offset==query-lo){kernel=&state.values;break;}
  if(!kernel)fail("unsupported floating-point grid for Signac singleton density");
  auto grid=[](double a,double b,int i){return i==511?b:a+i*((b-a)/511);};
  auto lower=[&](double a,double b,double x){int i=std::clamp(int((x-a)/((b-a)/511)),0,510);while(i>0&&x<grid(a,b,i))--i;while(i<510&&x>grid(a,b,i+1))++i;return i;};
  auto density=[&](int i){double x=grid(from,to,i);int j=lower(lo,hi,x);double left=grid(lo,hi,j),right=grid(lo,hi,j+1);return (*kernel)[j]+((*kernel)[j+1]-(*kernel)[j])*((x-left)/(right-left));};
  int i=lower(from,to,value);double left=grid(from,to,i),right=grid(from,to,i+1),yl=density(i),yr=density(i+1);
  return yl+(yr-yl)*((value-left)/(right-left));
}
}
