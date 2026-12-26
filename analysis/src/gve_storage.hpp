// Narrow suite storage and retained static-kernel primitives for the GVE
// algorithm (MIT, Copyright (c) 2022-24 Subhajit Sahu). Original licence and
// modification inventory: licenses/removed-gve-leiden-f741a40/.
// Modified: no graph IO, dynamic updates or generic graph containers.
#pragma once
#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>
#include <omp.h>
#define MSA_GVE_ASSERT(condition) ((void)0)
namespace msa::gve {
using std::vector; using std::tuple; using std::make_pair; using std::move;
using std::swap; using std::get; using std::min; using std::max;
using std::fill; using std::copy; using std::count;
struct None {};
template<class Weight, class Offset=std::size_t>
struct Graph {
  using key_type=uint32_t; using vertex_value_type=None; using edge_value_type=Weight;
  vector<Offset> offsets; vector<uint32_t> degrees,edgeKeys; vector<Weight> edgeValues;
  Graph(size_t vertices,size_t edges):offsets(vertices+1),degrees(vertices),edgeKeys(edges),edgeValues(edges){}
  size_t span()const noexcept{return degrees.size();}
  size_t order()const noexcept{return degrees.size();}
  size_t size()const noexcept{size_t count=0;for(auto d:degrees)count+=d;return count;}
  bool hasVertex(uint32_t vertex)const noexcept{return vertex<span();}
  size_t degree(uint32_t vertex)const noexcept{return hasVertex(vertex)?degrees[vertex]:0;}
  void respan(size_t vertices){offsets.resize(vertices+1);degrees.resize(vertices);}
  template<class Run>void forEachVertexKey(Run run)const noexcept{for(uint32_t v=0;v<span();++v)run(v);}
  template<class Run>void forEachEdge(uint32_t v,Run run)const noexcept{
    size_t e=offsets[v];for(size_t end=e+degrees[v];e<end;++e)run(edgeKeys[e],edgeValues[e]);
  }
  template<class Run>void forEachEdgeKey(uint32_t v,Run run)const noexcept{
    size_t e=offsets[v];for(size_t end=e+degrees[v];e<end;++e)run(edgeKeys[e]);
  }
};
// This private alias keeps the attributed kernel's type declarations legible.
// Its only key/vertex types are the suite's uint32_t / no-value graph.
template<class Key,class Vertex,class Weight,class Offset=std::size_t>
struct Storage {static_assert(std::is_same_v<Key,uint32_t> && std::is_same_v<Vertex,None>);using type=Graph<Weight,Offset>;};
template<class Key,class Vertex,class Weight,class Offset=std::size_t>
using DiGraphCsr=typename Storage<Key,Vertex,Weight,Offset>::type;
inline auto timeNow(){return std::chrono::steady_clock::now();}
template<class Time>float duration(Time begin,Time end){return std::chrono::duration<float,std::milli>(end-begin).count();}
template<class Run>float measureDuration(Run run){auto begin=timeNow();run();return duration(begin,timeNow());}
template<class Run>float measureDurationMarked(Run run,int repeat){
 float elapsed=0;for(int i=0;i<repeat;++i)run([&](auto mark){elapsed+=measureDuration(mark);});return elapsed/repeat;
}
inline double deltaModularity(double vcout,double vdout,double vtot,double ctot,double dtot,double M,double R=1){
 return (vcout-vdout)/M-R*vtot*(vtot+ctot-dtot)/(2*M*M);
}
template <class T>
inline void fillValueU(T *a, size_t N, const T& v) {
  MSA_GVE_ASSERT(a);
  fill(a, a+N, v);
}

template <class T>
inline void fillValueU(vector<T>& a, const T& v) {
  fill(a.begin(), a.end(), v);
}

template <class T>
inline void fillValueOmpU(T *a, size_t N, const T& v) {
  MSA_GVE_ASSERT(a);
  #pragma omp parallel for schedule(auto)
  for (size_t i=0; i<N; ++i)
    a[i] = v;
}

template <class T>
inline void fillValueOmpU(vector<T>& a, const T& v) {
  fillValueOmpU(a.data(), a.size(), v);
}

template <class T>
inline void addValueU(T *a, size_t N, const T& v) {
  MSA_GVE_ASSERT(a);
  for (size_t i=0; i<N; ++i)
    a[i] += v;
}

template <class T>
inline void addValueU(vector<T>& a, const T& v) {
  addValueU(a.data(), a.size(), v);
}

template <class TA, class TX>
inline void copyValuesW(TA *a, const TX *x, size_t N) {
  MSA_GVE_ASSERT(a && x);
  for (size_t i=0; i<N; ++i)
    a[i] = x[i];
}

template <class TA, class TX>
inline void copyValuesW(vector<TA>& a, const vector<TX>& x) {
  return copyValuesW(a.data(), x.data(), x.size());
}

template <class TA, class TX>
inline void copyValuesOmpW(TA *a, const TX *x, size_t N) {
  MSA_GVE_ASSERT(a && x);
  #pragma omp parallel for schedule(auto)
  for (size_t i=0; i<N; ++i)
    a[i] = x[i];
}

template <class TA, class TX>
inline void copyValuesOmpW(vector<TA>& a, const vector<TX>& x) {
  return copyValuesOmpW(a.data(), x.data(), x.size());
}

template <class TX>
inline size_t countValue(const TX *x, size_t N, const TX& v) {
  MSA_GVE_ASSERT(x);
  size_t a = 0;
  for (size_t i=0; i<N; ++i)
    if (x[i]==v) ++a;
  return a;
}

template <class TX>
inline size_t countValue(const vector<TX>& x, const TX& v) {
  return countValue(x.data(), x.size(), v);
}

template <class TX>
inline size_t countValueOmp(const TX *x, size_t N, const TX& v) {
  MSA_GVE_ASSERT(x);
  size_t a = 0;
  #pragma omp parallel for schedule(auto) reduction(+:a)
  for (size_t i=0; i<N; ++i)
    if (x[i]==v) ++a;
  return a;
}

template <class TX>
inline size_t countValueOmp(const vector<TX>& x, const TX& v) {
  return countValueOmp(x.data(), x.size(), v);
}

template <class TA, class TX>
inline TA inclusiveScanW(TA *a, const TX *x, size_t N, TA acc=TA()) {
  MSA_GVE_ASSERT(a && x);
  for (size_t i=0; i<N; ++i) {
    acc += x[i];
    a[i] = acc;
  }
  return acc;
}

template <class TA, class TX>
inline TA inclusiveScanW(vector<TA>& a, const vector<TX>& x, TA acc=TA()) {
  return inclusiveScanW(a.data(), x.data(), x.size(), acc);
}

template <class TA, class TX>
inline TA exclusiveScanW(TA *a, const TX *x, size_t N, TA acc=TA()) {
  MSA_GVE_ASSERT(a && x);
  for (size_t i=0; i<N; ++i) {
    TA t = x[i];
    a[i] = acc;
    acc += t;
  }
  return acc;
}

template <class TA, class TX>
inline TA exclusiveScanW(vector<TA>& a, const vector<TX>& x, TA acc=TA()) {
  return exclusiveScanW(a.data(), x.data(), x.size(), acc);
}

template <class TA, class TX>
inline TA exclusiveScanOmpW(TA *a, TA *buf, const TX *x, size_t N, TA acc=TA()) {
  MSA_GVE_ASSERT(a && x);
  int H = omp_get_max_threads();
  fillValueU(buf, H, TA());
  #pragma omp parallel
  {
    int T = omp_get_num_threads();
    int t = omp_get_thread_num();
    size_t chunkSize = (N + T - 1) / T;
    size_t i = min(t * chunkSize, N);
    size_t I = min(i + chunkSize, N);
    buf[t]   = exclusiveScanW(a+i, x+i, I-i);
  }
  inclusiveScanW(buf, buf, H);
  #pragma omp parallel
  {
    int T = omp_get_num_threads();
    int t = omp_get_thread_num();
    size_t chunkSize = (N + T - 1) / T;
    size_t i = min(t * chunkSize, N);
    size_t I = min(i + chunkSize, N);
    addValueU(a+i, I-i, t==0? acc : buf[t-1] + acc);
  }
  return buf[H-1] + acc;
}

template <class TA, class TX>
inline TA exclusiveScanOmpW(vector<TA>& a, vector<TA>& buf, const vector<TX>& x, TA acc=TA()) {
  return exclusiveScanOmpW(a.data(), buf.data(), x.data(), x.size(), acc);
}

template <class O, class K>
inline K csrDegree(const vector<O>& offsets, K u) {
  return offsets[u+1] - offsets[u];
}

template <class O, class K, class FP>
inline void csrForEachEdgeKey(const vector<O>& offsets, const vector<K>& edgeKeys, K u, FP fp) {
  O i = offsets[u];
  O I = offsets[u+1];
  for (; i<I; ++i)
    fp(edgeKeys[i]);
}

template <class O, class K, class FP>
inline void csrForEachEdgeKey(const vector<O>& offsets, const vector<K>& degrees, const vector<K>& edgeKeys, K u, FP fp) {
  O i = offsets[u];
  O I = offsets[u] + degrees[u];
  for (; i<I; ++i)
    fp(edgeKeys[i]);
}

template <class O, class K, class E, class FP>
inline void csrForEachEdgeKey(const vector<O>& offsets, const vector<K>& degrees, const vector<K>& edgeKeys, const vector<E>& edgeValues, K u, FP fp) {
  O i = offsets[u];
  O I = offsets[u] + degrees[u];
  for (; i<I; ++i)
    fp(edgeKeys[i], edgeValues[i]);
}

template <class O, class K>
inline void csrAddEdgeU(vector<K>& degrees, vector<K>& edgeKeys, const vector<O>& offsets, K u, K v) {
  O n = degrees[u]++;
  O i = offsets[u] + n;
  edgeKeys[i] = v;
}

template <class O, class K>
inline void csrAddEdgeOmpU(vector<K>& degrees, vector<K>& edgeKeys, const vector<O>& offsets, K u, K v) {
  O n = 0;
  #pragma omp atomic capture
  { n = degrees[u]; ++degrees[u]; }
  O i = offsets[u] + n;
  edgeKeys[i] = v;
}

template <class O, class K, class E>
inline void csrAddEdgeU(vector<K>& degrees, vector<K>& edgeKeys, vector<E>& edgeValues, const vector<O>& offsets, K u, K v, E w) {
  O n = degrees[u]++;
  O i = offsets[u] + n;
  edgeKeys[i]   = v;
  edgeValues[i] = w;
}

template <class O, class K, class E>
inline void csrAddEdgeOmpU(vector<K>& degrees, vector<K>& edgeKeys, vector<E>& edgeValues, const vector<O>& offsets, K u, K v, E w) {
  O n = 0;
  #pragma omp atomic capture
  { n = degrees[u]; ++degrees[u]; }
  O i = offsets[u] + n;
  edgeKeys[i]   = v;
  edgeValues[i] = w;
}

template <class G, class K>
inline double edgeWeight(const G& x, K u) {
  double a = 0;
  x.forEachEdge(u, [&](auto v, auto w) { a += w; });
  return a;
}

template <class G>
inline double edgeWeight(const G& x) {
  double a = 0;
  x.forEachVertexKey([&](auto u) { a += edgeWeight(x, u); });
  return a;
}

template <class G>
inline double edgeWeightOmp(const G& x) {
  using K = typename G::key_type;
  double a = 0;
  size_t S = x.span();
  #pragma omp parallel for schedule(auto) reduction(+:a)
  for (K u=0; u<S; ++u) {
    if (!x.hasVertex(u)) continue;
    a += edgeWeight(x, u);
  }
  return a;
}
}  // namespace msa::gve
