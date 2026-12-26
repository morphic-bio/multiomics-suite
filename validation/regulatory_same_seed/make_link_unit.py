import json
from pathlib import Path
import argparse
p=argparse.ArgumentParser();p.add_argument('reference',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
root=a.reference;r=json.loads((root/'links-1.json').read_text())
base='0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ';cn={v['name']:i for i,v in enumerate(r['peaks'])};gn={v['name']:i for i,v in enumerate(r['genes'])}
out=['// R-written synthetic fixture; exported by export_links_reference.R.', '#include "test.hpp"','#include "msa/regulatory.hpp"','using namespace msa;', 'TEST(regulatory_serial_Signac_R_fixture_five_seeds) {',' const std::vector<std::string> encoded={']
out+=[' "'+''.join(base[int(x)] for x in row)+'",' for row in r['counts']];out+=[' };',' std::vector<Triplet>ct,rt;std::vector<Interval>peaks;std::vector<Gene>genes;std::vector<double>gc;',' std::vector<std::string> chromosomes={"chr1","chr10","chr2","chr3"};', ' for(int p=0;p<720;++p){for(int c=0;c<37;++c){char z=encoded[p][c];int v=z>=\'A\'?z-\'A\'+10:z-\'0\';if(v)ct.push_back({c,p,float(v)});}', '  int64_t s=(p%180)*1000,e=s+int64_t((p%3)*20+80);if(p==178){s=501000;e=503001;}', '  Interval x;x.chrom=p/180;x.start=s;x.end=e;x.name=chromosomes[x.chrom]+"-"+std::to_string(s+1)+"-"+std::to_string(e);peaks.push_back(x);', '  const int g[]={35,37,41,43,45,47,49,51,53,55,57,59};gc.push_back(g[p%12]/100.);',' }']
for gene in r['genes']:
 i=gn[gene['name']];chrom=['chr1','chr10','chr2','chr3'].index(gene['chrom'])
 out.append(f' {{Gene g;g.chrom={chrom};g.start={gene["start"]};g.end={gene["end"]};g.strand=\'{gene["strand"]}\';g.name=g.id="{gene["name"]}";genes.push_back(g);}}')
 vals=r['rna'][r['rna_names'].index(gene['name'])];out.append(' {const float v[]={'+','.join(map(str,vals))+f'}};for(int c=0;c<37;++c)if(v[c])rt.push_back({{c,{i},v[c]}});}}')
out+=[' auto counts=csr_from_triplets(37,720,std::move(ct)),rna=csr_from_triplets(37,4,std::move(rt));', ' LinkOptions o;o.configured=true;o.capture_backgrounds=true;o.window="overlap";o.detection="more";o.sampler="signac";o.rng="r";o.pcolumn="one-sided";o.adjustment="none";o.trans="prefix";o.min_peaks=2;o.pvalue=1;o.chromosome_names=chromosomes;']
for seed in range(1,6):
 r=json.loads((root/f'links-{seed}.json').read_text());h=1469598103934665603
 for x in r['draws']:
  for i in [cn[x['peak']],gn[x['gene']],*[cn[z] for z in x['background']]]:h=((h^i)*1099511628211)&((1<<64)-1)
 out+=[' {',f' o.seed={seed};auto result=peak_gene_links(counts,rna,peaks,genes,gc,o);',f' CHECK_EQ(result.tested_pairs.size(),{len(r["draws"])});CHECK_EQ(result.table.rows(),{len(r["links"])});', ' uint64_t hash=1469598103934665603ull;auto put=[&](int64_t i){hash^=uint64_t(i);hash*=1099511628211ull;};', ' for(size_t i=0;i<result.tested_pairs.size();++i){put(result.tested_pairs[i].first);put(result.tested_pairs[i].second);for(auto b:result.background_draws[i])put(b);}',f' CHECK_EQ(hash,{h}ull);', ' const auto&g=result.table.find("gene")->str;const auto&p=result.table.find("peak")->str;', ' CHECK(result.table.find("padj")==nullptr);']
 for row in r['links'][::31]:
  out+=[' {size_t i=0;for(;i<g.size();++i)if(g[i]=="'+row['gene']+'"&&p[i]=="'+row['peak']+'")break;CHECK(i<g.size());',f' CHECK_NEAR(result.table.find("correlation")->f64[i],{row["score"]:.17g},1e-12);',f' CHECK_NEAR(result.table.find("z")->f64[i],{row["zscore"]:.17g},1e-12);',f' CHECK_NEAR(result.table.find("pval")->f64[i],{row["pvalue"]:.17g},1e-12);',' }']
 out+=[' }']
out+=['}'];a.output.write_text('\n'.join(out)+'\n')
