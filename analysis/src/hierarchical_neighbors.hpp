// Narrow static Euclidean HNSW adapted from hnswlib 0.9.0, Apache-2.0.
// Original licence and source inventory are retained under analysis/licenses/.
// Modified: suite-owned ordered adjacency and point views, serial insertion,
// per-query workspace; no persistence, deletion, update, filters or mutex graph.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <queue>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>
#if defined(__SSE__) && !defined(NO_MANUAL_VECTORIZATION)
#include <immintrin.h>
#endif

namespace msa::hierarchical_neighbors {
inline float scalar_squared(const float* a,const float* b,std::size_t n) {
  float total=0;
  for(std::size_t i=0;i<n;++i){const float d=a[i]-b[i];total+=d*d;}
  return total;
}
inline float squared_distance(const float* a,const float* b,std::size_t n) {
#if defined(__SSE__) && !defined(NO_MANUAL_VECTORIZATION)
  if(n%4==0||n>4){
    const bool wide=n%16==0||(n>16&&n%4!=0);
    const std::size_t prefix=wide?(n>>4<<4):(n>>2<<2);
    float total;
#if defined(__AVX512F__)
    if(wide&&__builtin_cpu_supports("avx512f")){
      __m512 sum=_mm512_set1_ps(0);
      for(std::size_t i=0;i<prefix;i+=16){const __m512 d=_mm512_sub_ps(_mm512_loadu_ps(a+i),_mm512_loadu_ps(b+i));sum=_mm512_add_ps(sum,_mm512_mul_ps(d,d));}
      alignas(64)float values[16];_mm512_store_ps(values,sum);total=values[0]+values[1]+values[2]+values[3]+values[4]+values[5]+values[6]+values[7]+values[8]+values[9]+values[10]+values[11]+values[12]+values[13]+values[14]+values[15];
    }else
#endif
#if defined(__AVX__)
    if(wide&&__builtin_cpu_supports("avx")){
      __m256 sum=_mm256_set1_ps(0);
      for(std::size_t i=0;i<prefix;i+=8){const __m256 d=_mm256_sub_ps(_mm256_loadu_ps(a+i),_mm256_loadu_ps(b+i));sum=_mm256_add_ps(sum,_mm256_mul_ps(d,d));}
      alignas(32)float values[8];_mm256_store_ps(values,sum);total=values[0]+values[1]+values[2]+values[3]+values[4]+values[5]+values[6]+values[7];
    }else
#endif
    {
      __m128 sum=_mm_set1_ps(0);
      for(std::size_t i=0;i<prefix;i+=4){const __m128 d=_mm_sub_ps(_mm_loadu_ps(a+i),_mm_loadu_ps(b+i));sum=_mm_add_ps(sum,_mm_mul_ps(d,d));}
      alignas(16)float values[4];_mm_store_ps(values,sum);total=values[0]+values[1]+values[2]+values[3];
    }
    if(prefix==n)return total;
    return total+scalar_squared(a+prefix,b+prefix,n-prefix);
  }
#endif
  return scalar_squared(a,b,n);
}
using Id=uint32_t;
using Pair=std::pair<float,Id>;
struct ByDistance { bool operator()(const Pair&a,const Pair&b)const noexcept{return a.first<b.first;} };
using Candidates=std::priority_queue<Pair,std::vector<Pair>,ByDistance>;
struct QueryState {
  std::vector<uint32_t> seen;
  uint32_t tag=0;
  explicit QueryState(std::size_t n):seen(n){}
  void begin(){if(++tag==0){std::fill(seen.begin(),seen.end(),0);tag=1;}}
};
class Index {
  const float* points_;
  std::size_t capacity_,dimensions_,ef_=10;
  struct Node { std::vector<std::vector<Id>> links; explicit Node(int level):links(level+1){} };
  std::vector<Node> nodes_;
  Id entry_=std::numeric_limits<Id>::max();
  int maximum_level_=-1;
  std::default_random_engine levels_{100};
  QueryState construction_;
  const float* point(Id id)const{return points_+std::size_t(id)*dimensions_;}
  float distance(const float*a,const float*b)const{return squared_distance(a,b,dimensions_);}
  Candidates beam(Id start,const float* query,int level,std::size_t limit,bool bare,QueryState& work)const {
    work.begin();Candidates nearest,candidates;
    float bound=distance(query,point(start));nearest.emplace(bound,start);candidates.emplace(-bound,start);work.seen[start]=work.tag;
    while(!candidates.empty()){
      Pair current=candidates.top();
      if(-current.first>bound&&(bare||nearest.size()==limit))break;
      candidates.pop();
      for(Id candidate:nodes_[current.second].links[level]){
        if(work.seen[candidate]==work.tag)continue;
        work.seen[candidate]=work.tag;const float d=distance(query,point(candidate));
        if(nearest.size()<limit||bound>d){
          candidates.emplace(-d,candidate);nearest.emplace(d,candidate);
          if(nearest.size()>limit)nearest.pop();
          if(!nearest.empty())bound=nearest.top().first;
        }
      }
    }
    return nearest;
  }
  void select_diverse(Candidates& candidates,std::size_t maximum)const {
    if(candidates.size()<maximum)return;
    std::priority_queue<Pair> closest;std::vector<Pair> retained;
    while(!candidates.empty()){closest.emplace(-candidates.top().first,candidates.top().second);candidates.pop();}
    while(!closest.empty()){
      if(retained.size()>=maximum)break;
      Pair current=closest.top();closest.pop();bool keep=true;
      for(Pair prior:retained)if(distance(point(prior.second),point(current.second)) < -current.first){keep=false;break;}
      if(keep)retained.push_back(current);
    }
    for(Pair retained_point:retained)candidates.emplace(-retained_point.first,retained_point.second);
  }
  Id connect(Id added,Candidates& candidates,int level) {
    const std::size_t maximum=level?16:32;
    select_diverse(candidates,16);std::vector<Id> selected;selected.reserve(16);
    while(!candidates.empty()){selected.push_back(candidates.top().second);candidates.pop();}
    if(selected.empty())throw std::runtime_error("HNSW: no insertion neighbor");
    const Id next=selected.back();nodes_[added].links[level]=selected;
    for(Id target:selected){
      auto& neighbors=nodes_[target].links[level];
      if(neighbors.size()<maximum)neighbors.push_back(added);
      else {
        Candidates replacement;replacement.emplace(distance(point(added),point(target)),added);
        for(Id prior:neighbors)replacement.emplace(distance(point(prior),point(target)),prior);
        select_diverse(replacement,maximum);neighbors.clear();
        while(!replacement.empty()){neighbors.push_back(replacement.top().second);replacement.pop();}
      }
    }
    return next;
  }
 public:
  Index(const float* points,std::size_t n,std::size_t dimensions):points_(points),capacity_(n),dimensions_(dimensions),construction_(n){
    if(n>std::numeric_limits<Id>::max())throw std::runtime_error("HNSW: too many input points");nodes_.reserve(n);
  }
  QueryState query_state()const{return QueryState(capacity_);}
  void set_ef(std::size_t ef){ef_=ef;}
  int maximum_level()const{return maximum_level_;}
  Id entry()const{return entry_;}
  int height(Id id)const{return static_cast<int>(nodes_[id].links.size())-1;}
  const std::vector<Id>& neighbors(Id id,int level)const{return nodes_[id].links[level];}
  void add() {
    if(nodes_.size()>=capacity_)throw std::runtime_error("HNSW: point capacity exceeded");
    const Id id=static_cast<Id>(nodes_.size());
    std::uniform_real_distribution<double> uniform(0.,1.);
    const int level=static_cast<int>(-std::log(uniform(levels_))*(1/std::log(16.)));
    nodes_.emplace_back(level);
    if(id==0){entry_=0;maximum_level_=level;return;}
    Id current=entry_;const float* query=point(id);
    if(level<maximum_level_){
      float closest=distance(query,point(current));
      for(int layer=maximum_level_;layer>level;--layer){
        bool changed=true;while(changed){changed=false;for(Id candidate:nodes_[current].links[layer]){
          const float d=distance(query,point(candidate));if(d<closest){closest=d;current=candidate;changed=true;}
        }}
      }
    }
    for(int layer=std::min(level,maximum_level_);layer>=0;--layer){
      auto candidates=beam(current,query,layer,200,false,construction_);current=connect(id,candidates,layer);
    }
    if(level>maximum_level_){entry_=id;maximum_level_=level;}
  }
  std::priority_queue<std::pair<float,std::size_t>> search(const float* query,std::size_t k,QueryState& work)const {
    std::priority_queue<std::pair<float,std::size_t>> result;if(nodes_.empty())return result;
    Id current=entry_;float closest=distance(query,point(current));
    for(int layer=maximum_level_;layer>0;--layer){
      bool changed=true;while(changed){changed=false;for(Id candidate:nodes_[current].links[layer]){
        const float d=distance(query,point(candidate));if(d<closest){closest=d;current=candidate;changed=true;}
      }}
    }
    auto candidates=beam(current,query,0,std::max(ef_,k),true,work);
    while(candidates.size()>k)candidates.pop();
    while(!candidates.empty()){const Pair p=candidates.top();result.emplace(p.first,std::size_t(p.second));candidates.pop();}
    return result;
  }
};
}  // namespace msa::hierarchical_neighbors
