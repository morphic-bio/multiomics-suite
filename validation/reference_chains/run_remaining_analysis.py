#!/usr/bin/env python3
"""Fresh native full-stage runs and independent original-package analyses.

Counter runs are immutable inputs and retain their own measured timings. This
driver never presents a resumed downstream attempt as a newly timed full chain.
"""
import argparse
import csv
import fcntl
import json
import os
from pathlib import Path
import shutil
import time
import traceback

from run_pbmc import BINARY_SHA, REF, R_IMAGE, sections, sha, write, run_command
from run_remaining_counts import SAMPLES


def prepare(a,sample,root,counter):
    root.mkdir(parents=True,exist_ok=False)
    snapshots=root/'scripts';snapshots.mkdir()
    for name in ['run_remaining_analysis.py','multiassay_reference.R','feature_reference.R','audit_remaining.py']:
        shutil.copyfile(Path(__file__).with_name(name),snapshots/name)
    original=a.cloud/('native-stages-v2' if sample=='catatac' else 'other-native-stages-v1/'+sample)
    depth=getattr(a,'depth','2000000')
    experiment=getattr(a,'experiment',None)
    inputs_receipt=getattr(a,'inputs_receipt',None)
    if depth=='full':
        assert experiment and inputs_receipt
    exp=sections(experiment or original/'experiment.csv')
    config=json.loads((original/'analysis-spec.json').read_text())
    write(root/'native-spec.json',config)
    options=dict(exp['[analysis]'])
    options.update(spec=str(root/'native-spec.json'),regulatory='no',perturbation='no')
    exp['[analysis]']=list(options.items())
    with (root/'experiment.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        for key,rows in exp.items():
            w.writerow([key]);w.writerows(rows);w.writerow([])
    cfg={'scope':'independent_cr_arc','sample':sample,'output':str(root/'reference'),
        'matrix_h5':str(counter/'cr/outs/filtered_feature_bc_matrix.h5'),
        'raw_matrix_h5':str(counter/'cr/outs/raw_feature_bc_matrix.h5'),
        'arc_peaks':str(counter/'arc/outs/atac_peaks.bed'),
        'fragments':str(counter/'arc/outs/atac_fragments.tsv.gz'),
        'feature_sets':str(counter/'feature_sets.json'),
        'guide_calls':str(counter/'cr/outs/crispr_analysis/protospacer_calls_per_cell.csv'),
        'gtf':str(REF/'genes/genes.gtf.gz'),'fasta':str(REF/'fasta/genome.fa'),
        'motifs':str(a.motifs),'threads':8,'seed':0,'hvg':500,'dims':10,
        'resolution':1,'min_rna_counts':50,'min_rna_genes':30,'min_atac_fragments':25,
        'min_tsse':1,'max_nucleosome':2,'macs3':'/usr/local/bin/macs3','links':True,
        'extension_script':str(snapshots/'feature_reference.R'),
        'control':'Vehicle' if sample=='dogmaplex' else 'NT',
        'neighbors':20 if sample=='catatac' else 5,
        'perturbation_type':'KD' if sample in ['catatac','zhao_CRISPRi'] else 'KO' if sample=='zhao_CRISPRko' else 'perturbed'}
    if sample=='catatac' or sample.startswith('zhao_'):
        shutil.copyfile(original/'guide_to_target.tsv',root/'guide_to_target.tsv')
        cfg['guide_design']=str(root/'guide_to_target.tsv')
    if sample=='dogmaplex':
        design=dict(exp['[design]'])
        cfg.update(plate_map=design['hash_sample_attributes'],compound_map=design['feature_call_conditions'],
            hash_pairs='/data/multiomics-suite-da-peak-markers-20261004/manifests/dogmaplex/hash_pair_samples.tsv')
    if sample=='hiv':
        cfg['hiv_state']='/data/hiv_dogma_gse239916/star_four_arm_full/hiv_state_counts.tsv'
    write(root/'config.json',cfg)
    counter_summary=json.loads((counter/'summary.json').read_text())
    if depth!='full':
        assert counter_summary['completed'],'counters incomplete: '+str(counter)
    counter_plan=json.loads((counter/'plan.json').read_text())
    assert counter_plan['depth']==(2000000 if depth=='2000000' else 'full')
    plan={'sample':sample,'depth':counter_plan['depth'],'binary_sha256':sha(a.binary),
        'R_image':R_IMAGE,'counter_origin':str(counter),'counter_plan_sha256':sha(counter/'plan.json'),
        'counter_timings':counter_summary,'scripts':{p.name:sha(p) for p in snapshots.iterdir()},
        'affinity':sorted(os.sched_getaffinity(0)),
        'timing_contract':'Fresh native count/analysis plus regulatory and perturbation; fresh R on completed independent CR/ARC. Count times retain their original provenance; adapters included. No partial-stage resume.',
        'motifs_sha256':sha(a.motifs),
        'design_inputs':{key:{'path':cfg[key],'sha256':sha(cfg[key])} for key in
            ['guide_design','plate_map','compound_map','hash_pairs','hiv_state'] if key in cfg},
        'extra_R_library':{str(p.relative_to(a.r_library)):sha(p) for p in sorted(a.r_library.rglob('*')) if p.is_file()}}
    build_receipt=getattr(a,'build_receipt',None)
    if build_receipt:
        build=json.loads(build_receipt.read_text())
        assert build['status']=='complete' and plan['binary_sha256']==build['binary_sha256']
        plan['build_receipt']={'path':str(build_receipt),'sha256':sha(build_receipt),
            'input_digest':build['input_digest'],'analysis_components':build['inputs']['analysis_components']}
    else:
        assert plan['binary_sha256']==BINARY_SHA
    if inputs_receipt:
        receipt=json.loads(inputs_receipt.read_text())
        assert receipt['complete'] and counter_plan['inputs_receipt_sha256']==sha(inputs_receipt)
        libs=[dict(zip(exp['[libraries]'][0],row)) for row in exp['[libraries]'][1:]]
        files=[p for lib in libs for p in sorted(Path(lib['fastqs']).glob('*.fastq.gz'))]
        expected={x['path']:(x['verified_bytes'],x['verified_sha256']) for x in receipt['files']}
        assert len(expected)==len(receipt['files'])==len(files)
        assert expected=={str(p):(p.stat().st_size,sha(p)) for p in files}
        plan['inputs_receipt_sha256']=sha(inputs_receipt)
    assert plan['motifs_sha256']=='cb31c69008215438ee3fe7cb0c784f310138c4671a25837a6a605fafe3507c27'
    write(root/'plan.json',plan)
    return original,cfg


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cloud',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--counter-runs',type=Path,nargs='+',required=True)
    p.add_argument('--binary',type=Path,required=True)
    p.add_argument('--r-library',type=Path,required=True)
    p.add_argument('--motifs',type=Path,required=True)
    p.add_argument('--samples',nargs='+',choices=SAMPLES,default=SAMPLES)
    p.add_argument('--depth',choices=['2000000','full'],default='2000000')
    p.add_argument('--experiment',type=Path)
    p.add_argument('--inputs-receipt',type=Path)
    p.add_argument('--build-receipt',type=Path)
    a=p.parse_args()
    if a.depth=='full':
        assert len(a.samples)==1 and a.experiment and a.inputs_receipt and a.build_receipt
    assert sorted(os.sched_getaffinity(0))==list(range(16))
    a.out.mkdir(parents=True,exist_ok=False)
    summary={}
    env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='8',OMP_NUM_THREADS='8');env.pop('OPENBLAS_CORETYPE',None)
    with (a.cloud/'timing.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        for sample in a.samples:
            root=a.out/sample
            result={'completed':False,'steps':{}}
            summary[sample]=result
            try:
                candidates=[p/sample for p in a.counter_runs if (p/sample/'summary.json').is_file()
                    and (a.depth=='full' or json.loads((p/sample/'summary.json').read_text())['completed'])]
                assert len(candidates)==1,('need one independent counter pair',sample,candidates)
                original,cfg=prepare(a,sample,root,candidates[0])
                commands=[('native_count',[str(a.binary),'count','--experiment',str(root/'experiment.csv'),'--out-dir',str(root/'native')]),
                    ('native_regulatory',[str(a.binary),'analyze','regulatory','--input',str(root/'native/analysis/run/analysis.h5mu'),
                        '--out-dir',str(root/'native/analysis/regulatory'),'--fasta',str(REF/'fasta/genome.fa'),
                        '--gtf',str(REF/'genes/genes.gtf.gz'),'--group-column','wnn_leiden','--threads','8','--links','yes',
                        '--marker-missing','finite','--marker-min-cells','3'])]
                if sample!='hiv':
                    stages=json.loads((original/'count/multiomics_run.json').read_text())['stages']
                    command=next(s for s in stages if s['name']=='analysis_perturbation')['commands'][0]['argv']
                    command=[s.replace(str(original/'count'),str(root/'native')) for s in command]
                    command[0]=str(a.binary)
                    commands.append(('native_perturbation',command))
                commands.append(('reference',['sudo','docker','run','--rm','--network','none','--cpuset-cpus','0-15',
                    '--user',f'{os.getuid()}:{os.getgid()}',
                    '-e','OPENBLAS_NUM_THREADS=1','-e','OMP_NUM_THREADS=1','-e','OPENBLAS_CORETYPE=Haswell',
                    '-e','R_LIBS_USER='+str(a.r_library),'-v','/data:/data',
                    '-v','/usr/bin/time:/benchmark-time:ro','--entrypoint','/benchmark-time',R_IMAGE,
                    '-v','-o',str(root/'reference.process.time.txt'),'Rscript',str(root/'scripts/multiassay_reference.R'),str(root/'config.json')]))
                for name,command in commands:
                    print('START',sample,name,flush=True)
                    try:
                        if name=='reference':
                            assert json.loads((candidates[0]/'summary.json').read_text())['completed'], 'independent counters failed; native results retained'
                        result['steps'][name]=run_command(command,root,name,env)
                    except Exception as e:
                        result['steps'][name]={'completed':False,'error':str(e)}
                    write(root/'summary.json',result);write(a.out/'summary.json',summary)
                result['completed']=all(s.get('exit_code')==0 for s in result['steps'].values())
                from audit_remaining import audit
                result['audit']=audit(root)
                write(root/'audit.json',result['audit'])
            except Exception as e:
                result.update(error=str(e),traceback=traceback.format_exc())
            if root.exists():write(root/'summary.json',result)
            write(a.out/'summary.json',summary)
            print('FINISH',sample,result.get('completed'),flush=True)
    if not all(x.get('audit',{}).get('core_passed') for x in summary.values()):
        raise SystemExit(1)


if __name__=='__main__':
    main()
