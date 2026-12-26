"""Describe deterministic motif-scan counterexamples; differences are evidence."""
import argparse
import json
from pathlib import Path
import pandas as pd
import numpy as np

p=argparse.ArgumentParser();p.add_argument('reference',type=Path);p.add_argument('native',type=Path);p.add_argument('output',type=Path);p.add_argument('--positions',type=Path);a=p.parse_args()
r=json.loads(a.reference.read_text());n=pd.read_csv(a.native,sep='\t')
rows=[]
for profile in r:
    ident=profile['id'];value=profile['5e-05'];words=[value] if isinstance(value,str) else value
    x,y=set(words),set(n.loc[n.id==ident,'word'])
    assert all(len(word)==profile['length'] for word in x|y)
    native_record=json.loads(Path(str(a.native)+'.'+ident+'.json').read_text())
    rows.append(dict(id=ident,length=profile['length'],population=profile['population'],
        R_hits=len(x),native_hits=len(y),R_only=sorted(x-y),native_only=sorted(y-x),
        background=native_record['base_frequencies'],native_threshold=native_record['thresholds'][0],
        native_tail=native_record['actual_null_tail'][0]))
result=dict(sequence_layout='NN + exhaustive A/C/G/T word + NN',pseudocount=.8,pvalue=5e-5,
            backgrounds='uniform 0.25 for each base',profiles=rows)
if a.positions:
    positions=json.loads(a.positions.read_text());tails=[]
    for profile in r:
        if profile['id'] not in positions:continue
        hits=positions[profile['id']];length=profile['length']
        assert hits and all(h['start']==3 and h['end']==length+2 for h in hits)
        pwm=np.asarray(profile['pwm']);assert pwm.shape==(4,length)
        index=np.arange(4**length);score=np.zeros(len(index))
        for i in range(length):score+=pwm[(index//(4**i))%4,i]
        threshold=min(h['score'] for h in hits);slack=1e-12
        count=int(np.sum(score>=threshold-slack))
        tails.append(dict(id=profile['id'],extra_hit_log2_score=threshold,
            forward_words_at_or_above=count,per_strand_uniform_probability=count/(4**length),
            numerical_tie_slack=slack,positions_wholly_inside_word=True))
    result['extra_hit_score_tail_diagnostic']=tails
a.output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
