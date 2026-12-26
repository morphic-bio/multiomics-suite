"""Reduce public R exports to small compiled regression fixtures."""
import argparse
import json
from pathlib import Path

p=argparse.ArgumentParser();p.add_argument('sampling',type=Path);p.add_argument('background',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
def arr(x):return x if isinstance(x,list) else [x]
def vec(x):return '{'+','.join(str(v) for v in arr(x))+'}'
out=['// Generated from public R exports by make_unit_fixtures.py.',
     '#include "test.hpp"','#include "msa/regulatory.hpp"','#include "msa/regulatory_rng.hpp"',
     'using namespace msa;']
for i,c in enumerate(json.loads(a.sampling.read_text())):
    if c['replace'] or c['seed'] not in (1,42) or c['n'] not in (1,3,17,65):continue
    out += [f'TEST(regulatory_weighted_R_fixture_{i}) {{',f' DoubletFinderRng rng({c["seed"]});',
            f' const std::vector<double> weights={vec(c["weights"])};',
            f' const std::vector<int64_t> expected={vec(c["selected"])};',
            ' CHECK(r_weighted_sample_without_replacement(rng,weights,expected.size())==expected);',
            f' for(double value:std::vector<double>{vec(c["after"])}) CHECK_NEAR(rng.uniform(),value,6e-16);','}']
for i,c in enumerate(json.loads((a.background/'alias.json').read_text())):
    n=len(c['membership'])
    if c['seed'] not in (1,42) or n not in (5,17):continue
    out += [f'TEST(regulatory_chromvar_alias_R_fixture_{i}) {{',f' DoubletFinderRng rng({c["seed"]});',
            f' const std::vector<int> membership={vec(c["membership"])};',
            f' const std::vector<double> density={vec(c["density"])};',
            ' const std::vector<std::vector<double>> prob={'+','.join(vec(x) for x in c['probability'])+'};',
            ' const std::vector<std::vector<int64_t>> expected={'+','.join(vec(x) for x in c['back'])+'};',
            ' for(size_t from=0;from<density.size();++from) {',
            '  if(density[from]==0)continue;std::vector<double>w(membership.size());',
            '  for(size_t i=0;i<w.size();++i)w[i]=prob[from][membership[i]]/density[membership[i]];',
            '  ChromvarAliasSampler sampler(w);',
            '  for(size_t p=0;p<w.size();++p)if(membership[p]==from)',
            '   for(auto expected_draw:expected[p])CHECK_EQ(sampler.draw(rng),expected_draw);',' }',
            f' for(double value:std::vector<double>{vec(c["after"])})CHECK_NEAR(rng.uniform(),value,6e-16);','}']
out += ['TEST(regulatory_complete_small_chromvar_R) {',
        ' std::vector<Triplet> ct,mt;std::vector<double>gc;',
        ' for(int p=1;p<=137;++p){gc.push_back(((p*13)%71+15)/100.);',
        '  for(int c=1;c<=19;++c){int v=((p*7+c*11+p*c)%23)*(p%7+1);if(v)ct.push_back({c-1,p-1,float(v)});}',
        '  for(int m=1;m<=5;++m)if((p*m+p%3)%(m+3)==0)mt.push_back({p-1,m-1,1});}',
        ' auto counts=csr_from_triplets(19,137,std::move(ct));auto matches=csr_from_triplets(137,5,std::move(mt));',
        ' BackgroundOptions o;o.draw="chromvar";']
for f in sorted(a.background.glob('small-*.json')):
    c=json.loads(f.read_text());h=1469598103934665603
    for row in c['back']:
        for v in row:h=((h^v)*1099511628211)&((1<<64)-1)
    out += [' {',f' o.seed={c["seed"]};auto bg=background_peaks(counts,gc,o);',
            ' uint64_t hash=1469598103934665603ull;for(auto v:bg.values){hash^=uint64_t(v);hash*=1099511628211ull;}',
            f' CHECK_EQ(hash,{h}ull);']
    if c['seed']==1:
        out += [' auto cv=chromvar(counts,matches,bg,1);']
        for native,key in [('deviations','deviations'),('z','z')]:
            vals=[c[key][m][cell] for cell in range(19) for m in range(5)]
            out += [f' const std::vector<double> expected_{native}={vec(vals)};',
                    f' for(size_t i=0;i<expected_{native}.size();++i)CHECK_NEAR(cv.{native}.values[i],expected_{native}[i],3e-12);']
    out += [' }']
out += ['}']
a.output.write_text('\n'.join(out)+'\n')
