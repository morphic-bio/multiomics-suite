"""Build a one-thread, instrumented copy without changing the production binary.

Usage: profile_native.py SOURCE_ROOT RELEASE_BUILD NEW_OUTPUT_DIRECTORY

Requires a matching Unix Makefiles release build. Only doubletfinder.cpp is
recompiled, with that build's compiler flags; other objects are reused. Timers
cover its main stages and separate distance evaluation from neighbor sorting.
Run the resulting binary under the host's CPU affinity policy. Its stderr
contains DF_PROFILE entries. This is wall-time instrumentation, not sampling;
use uninstrumented binaries for performance comparisons.
"""
from pathlib import Path
import json, shlex, subprocess, sys, hashlib

repo, build, out = map(Path, sys.argv[1:])
out.mkdir(parents=True, exist_ok=False)
src = (repo / 'analysis/src/doubletfinder.cpp').read_text()
original_sha = hashlib.sha256(src.encode()).hexdigest()
support = r'''
#include <array>
#include <cstdio>
namespace dfprof {
using Clock=std::chrono::steady_clock;
using Tick=Clock::time_point;
std::array<double,14> seconds{};
void mark(int index, Tick& last) {
  const auto now=Clock::now();
  seconds[index]+=std::chrono::duration<double>(now-last).count();last=now;
}
template<class F> auto measure(int index,F&& f) {
  auto start=Clock::now();auto result=f();mark(index,start);return result;
}
struct Report {
  Tick start=Clock::now();
  Report() { seconds.fill(0); }
  ~Report() {
    const char* labels[]={"hvg","normalize","scale","constant_features","pca","copy_pcs",
      "augment","annotation","neighbor_allocate","neighbor_distance","neighbor_sort",
      "neighbor_counts","bimodality","subset"};
    for(int i=0;i<14;++i) std::fprintf(stderr,"DF_PROFILE %s %.9f\n",labels[i],seconds[i]);
    std::fprintf(stderr,"DF_PROFILE total %.9f\n",std::chrono::duration<double>(Clock::now()-start).count());
  }
};
}
'''
src = src.replace('namespace msa {', support+'\nnamespace msa {', 1)
def replace(old, new, count=1):
    global src
    assert src.count(old)==count, (old, src.count(old))
    src=src.replace(old,new)
replace('  DoubletFinderStep out;', '  auto timing=dfprof::Clock::now();\n  DoubletFinderStep out;')
replace('  out.scaled_features=fixed_features?', '  dfprof::mark(0,timing);\n  out.scaled_features=fixed_features?')
replace('#pragma omp parallel for num_threads(o.threads) schedule(static)', '  dfprof::mark(1,timing);\n#pragma omp parallel for num_threads(o.threads) schedule(static)')
replace('  if(diagnostics) {', '  dfprof::mark(2,timing);\n  if(diagnostics) {')
replace('  irlba::Options<Eigen::VectorXd> svopt;', '  dfprof::mark(3,timing);\n  irlba::Options<Eigen::VectorXd> svopt;')
replace('  if(!sv.metrics.converged)', '  dfprof::mark(4,timing);\n  if(!sv.metrics.converged)')
replace('  return out;\n}\nDenseMatrix pann', '  dfprof::mark(5,timing);\n  return out;\n}\nDenseMatrix pann')
replace('auto merged=augment(sampled,pairs);', 'auto merged=dfprof::measure(6,[&]{return augment(sampled,pairs);});')
replace('auto merged=augment(x,pairs);', 'auto merged=dfprof::measure(6,[&]{return augment(x,pairs);});')
replace('initial.annotations=doubletfinder_annotations(initial.pcs,o.cluster_k,o.cluster_resolution,o.seed,o.threads,o.cluster_starts,o.cluster_iterations);', 'initial.annotations=dfprof::measure(7,[&]{return doubletfinder_annotations(initial.pcs,o.cluster_k,o.cluster_resolution,o.seed,o.threads,o.cluster_starts,o.cluster_iterations);});')
replace('    std::vector<std::pair<double,int32_t>> d(pcs.rows);', '    auto timing=dfprof::Clock::now();\n    std::vector<std::pair<double,int32_t>> d(pcs.rows);\n    dfprof::mark(8,timing);')
ranking='std::partial_sort(d.begin(),d.begin()+maxk+1,d.end());' if 'std::partial_sort(d.begin(),d.begin()+maxk+1,d.end());' in src else 'detail::doubletfinder_nearest_prefix(d,maxk+1);'
replace(ranking, 'dfprof::mark(9,timing);\n    '+ranking+'\n    dfprof::mark(10,timing);')
replace('out.at(i,p)=double(prefix[ks[p]])/ks[p];', 'out.at(i,p)=double(prefix[ks[p]])/ks[p];\n    dfprof::mark(11,timing);')
replace('const double b=doubletfinder_bimodality(scores);', 'const double b=dfprof::measure(12,[&]{return doubletfinder_bimodality(scores);});')
replace('auto sampled=select_rows(x,subset);', 'auto sampled=dfprof::measure(13,[&]{return select_rows(x,subset);});')
replace('  validate_doubletfinder_options(o);', '  if(o.threads!=1) fail("profiling copy requires one thread");\n  dfprof::Report report;\n  validate_doubletfinder_options(o);')
(out/'doubletfinder-profile.cpp').write_text(src)
flags=(build/'CMakeFiles/msanalysis.dir/flags.make').read_text()
def flag(name): return shlex.split(next(s.split(' = ',1)[1] for s in flags.splitlines() if s.startswith(name+' = ')))
obj=out/'doubletfinder-profile.o'
compiler=shlex.split((build/'CMakeFiles/multiomics-analyze.dir/link.txt').read_text())[0]
compile=[compiler,*flag('CXX_DEFINES'),*flag('CXX_INCLUDES'),'-I'+str(repo/'analysis/src'),*flag('CXX_FLAGS'),'-c',str(out/'doubletfinder-profile.cpp'),'-o',str(obj)]
subprocess.run(compile,check=True)
link=shlex.split((build/'CMakeFiles/multiomics-analyze.dir/link.txt').read_text())
link[link.index('-o')+1]=str(out/'multiomics-analyze')
link.insert(link.index('libmsanalysis.a'),str(obj))
subprocess.run(link,cwd=build,check=True)
headers={name:hashlib.sha256((repo/'analysis/src'/name).read_bytes()).hexdigest()
         for name in ['doubletfinder_neighbors.hpp'] if (repo/'analysis/src'/name).exists()}
(out/'receipt.json').write_text(json.dumps({'source_sha256':original_sha,'headers':headers,'compile':compile,'link':link,'cwd':str(build)},indent=2)+'\n')
