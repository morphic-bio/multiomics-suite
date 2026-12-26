#!/usr/bin/env python3
"""Fresh matched PBMC run: suite vs Cell Ranger ARC + original R packages.

Defaults to the frozen 2M cloud ladder; full depth requires a verified input
receipt and explicit experiment. Requires dedicated CPU affinity. Timing includes
subprocess startup and output writing, but excludes
download, installation, checksums and auditing. One host-wide lock spans both
arms. Failure records are preserved and never produce a speed ratio.
"""
import argparse
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import time
import traceback

R_IMAGE = 'sha256:4b3eed2736194576a7f0001f5cc50498bb42185afbbc6ff5947b7f65c771df8a'
BINARY_SHA = 'c90f3fafed39435995106eca275b7ab4a121b23f0b0d1972baded385b42a15f1'
REF = Path('/data/refdata-cellranger-arc-GRCh38-2020-A-2.0.0')


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(8 << 20), b''):
            h.update(b)
    return h.hexdigest()


def write(path, value):
    tmp = path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(value, indent=2)+'\n')
    tmp.replace(path)


def sections(path):
    result, name = {}, None
    for row in csv.reader(path.read_text().splitlines()):
        if not row or not any(row) or row[0].startswith('#'):
            continue
        if row[0].startswith('['):
            name = row[0]; result[name] = []
        else:
            result[name].append(row)
    return result


def run_command(argv, cwd, name, env):
    record = {'argv': argv, 'cwd': str(cwd), 'started_unix': time.time(),
              'affinity': sorted(os.sched_getaffinity(0))}
    write(cwd/(name+'.command.json'), record)
    before = time.monotonic()
    with (cwd/(name+'.log')).open('w') as log:
        p = subprocess.run(['/usr/bin/time', '-v', '-o', str(cwd/(name+'.time.txt')),
                            *argv], cwd=cwd, env=env, stdout=log, stderr=subprocess.STDOUT)
    record.update(exit_code=p.returncode, wall_seconds=time.monotonic()-before,
                  ended_unix=time.time())
    write(cwd/(name+'.execution.json'), record)
    if p.returncode:
        raise RuntimeError(f'{name} failed ({p.returncode}); see {cwd}/{name}.log')
    return record


def prepare(a):
    root = a.out.resolve()
    root.mkdir(parents=True, exist_ok=False)
    snapshots=root/'scripts'; snapshots.mkdir()
    for name in ['run_pbmc.py','pbmc_reference.R','audit_pbmc.py','archive_results.py']:
        shutil.copyfile(Path(__file__).with_name(name),snapshots/name)
    exp = sections(a.experiment or a.cloud/'fixed/ladder/experiments/2000000/pbmc.csv')
    libs = [dict(zip(exp['[libraries]'][0], r)) for r in exp['[libraries]'][1:]]
    assert len(libs) == 2
    files = [p for row in libs for p in sorted(Path(row['fastqs']).glob('*.fastq.gz'))]
    if a.depth == '2000000':
        assert len(files) == 5, 'expected frozen single-lane 2M GEX pair + ATAC triple'
    else:
        assert a.experiment and a.inputs_receipt, 'full depth requires explicit experiment and verified inputs'
        assert len(files) == 16, 'expected both full GEX lanes and all four ATAC lanes, excluding index reads'
    plan = {'depth': 2000000 if a.depth == '2000000' else 'full', 'sample': 'pbmc', 'links': True,
        'inputs': [{'path':str(p), 'bytes':p.stat().st_size, 'sha256':sha(p)} for p in files],
        'binary':str(a.binary), 'binary_sha256':sha(a.binary), 'R_image':R_IMAGE,
        'R_OPENBLAS_CORETYPE':'Haswell',
        'scripts':{p.name:sha(p) for p in [Path(__file__), Path(__file__).with_name('pbmc_reference.R')]},
        'affinity':sorted(os.sched_getaffinity(0)),
        'hardware':subprocess.check_output(['lscpu','-J'],text=True),
        'timing_contract': 'Serialized fresh runs; warm local inputs; no BAM, ARC secondary enabled, no typing. Includes mandatory adapters/output writing. Original packages use own calls and own downstream results. Native 8 RNA+8 ATAC permits; analysis 8 threads; ARC 16 cores; physical cap 16.'}
    if a.build_receipt:
        build = json.loads(a.build_receipt.read_text())
        assert build['status'] == 'complete' and plan['binary_sha256'] == build['binary_sha256']
        plan['build_receipt'] = {'path': str(a.build_receipt), 'sha256': sha(a.build_receipt),
            'input_digest': build['input_digest'], 'analysis_components': build['inputs']['analysis_components']}
    else:
        assert plan['binary_sha256'] == BINARY_SHA
    if a.inputs_receipt:
        inputs = json.loads(a.inputs_receipt.read_text())
        assert inputs['complete']
        expected = {x['path']: (x['verified_bytes'], x['verified_sha256']) for x in inputs['files']}
        assert expected == {x['path']: (x['bytes'], x['sha256']) for x in plan['inputs']}
        plan['inputs_receipt_sha256'] = sha(a.inputs_receipt)
    assert sha(a.motifs) == 'cb31c69008215438ee3fe7cb0c784f310138c4671a25837a6a605fafe3507c27'
    plan['motifs_sha256'] = sha(a.motifs)
    plan['ARC_version'] = subprocess.check_output([str(a.arc),'--version'],text=True).strip()
    assert plan['ARC_version'] == 'cellranger-arc 2.2.0'
    plan['ARC_launcher_sha256'] = sha(a.arc)
    plan['R_image_inspect'] = json.loads(subprocess.check_output(['sudo','docker','image','inspect',R_IMAGE],text=True))[0]
    assert (a.r_library/'presto/DESCRIPTION').is_file()
    plan['extra_R_library']={'path':str(a.r_library),
        'presto_source_commit':'7636b3d0465c468c35853f82f1717d3a64b3c8f6',
        'files':{str(p.relative_to(a.r_library)):sha(p) for p in sorted(a.r_library.rglob('*')) if p.is_file()}}
    write(root/'plan.json',plan)
    if not a.reference_run:
        (root/'reference').mkdir()
        with (root/'reference/libraries.csv').open('w') as f:
            w=csv.writer(f); w.writerow(['fastqs','sample','library_type'])
            for r in libs:
                w.writerow([r['fastqs'],r['sample'],r['library_type']])
    params = {'cell-filter':'thresholds','min-rna-counts':50,'min-rna-genes':30,
        'min-atac-fragments':25,'min-tsse':1,'max-nucleosome-signal':2,
        'doublets':'iterative-xgb','doublet-stage':'pre-qc','doublet-action':'remove',
        'rna-n-hvg':500,'rna-n-pcs':10,'atac-n-comps':10,'tile-matrix':'no',
        'markers':'wilcoxon','seed':0}
    write(root/'native-spec.json',{'schema_version':1,'command':'run','dialect':'native','parameters':params})
    # Run regulatory once explicitly: count currently cannot forward --links yes.
    exp['[analysis]'] = [['spec',str(root/'native-spec.json')],['run','yes'],
                        ['regulatory','no'],['perturbation','no'],['atac_markers','lr']]
    with (root/'experiment.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        for name,rows in exp.items():
            w.writerow([name]);w.writerows(rows);w.writerow([])
    cfg={'scope':'independent_arc','output':str(root/'reference/downstream'),
        'matrix_h5':str(root/'reference/arc/outs/filtered_feature_bc_matrix.h5'),
        'fragments':str(root/'reference/arc/outs/atac_fragments.tsv.gz'),
        'gtf':str(REF/'genes/genes.gtf.gz'),'fasta':str(REF/'fasta/genome.fa'),
        'motifs':str(a.motifs),'threads':8,'seed':0,'hvg':500,'dims':10,
        'resolution':1,'min_rna_counts':50,'min_rna_genes':30,'min_atac_fragments':25,
        'min_tsse':1,'max_nucleosome':2,'macs3':'/usr/local/bin/macs3','links':True}
    if a.reference_run:
        origin=a.reference_run.resolve()
        old=json.loads((origin/'plan.json').read_text())
        oldsummary=json.loads((origin/'summary.json').read_text())
        record=json.loads((origin/'reference/downstream/record.json').read_text())
        receipt=json.loads(origin.with_name(origin.name+'.archive.json').read_text())
        assert receipt['sha256']==receipt['readback_sha256']
        assert oldsummary['arms']['reference']['completed'] and record['completed']
        assert all(s['status']=='complete' for s in record['stages'].values())
        assert all(x<1e-4 for x in record['svd_validation'].values())
        assert record['parallel']['OPENBLAS_CORETYPE']=='Haswell'
        for key in ['inputs','R_image','R_OPENBLAS_CORETYPE','motifs_sha256','ARC_version','ARC_launcher_sha256','affinity','extra_R_library']:
            assert old[key]==plan[key], 'reference reuse mismatch: '+key
        assert old['scripts']['pbmc_reference.R']==sha(snapshots/'pbmc_reference.R')
        paths={'output','matrix_h5','fragments'}
        assert {k:v for k,v in cfg.items() if k not in paths}=={
            k:v for k,v in record['config'].items() if k not in paths}
        (root/'reference').symlink_to(os.path.relpath(origin/'reference',root),target_is_directory=True)
        plan['reference_origin']={'root':str(origin),'plan_sha256':sha(origin/'plan.json'),
            'archive':receipt,'scope':'Entire untouched fresh ARC+R arm, measured before this fresh native arm; reference timings are reused, not newly measured.'}
        write(root/'plan.json',plan)
    else:
        write(root/'reference/config.json',cfg)
    return root


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cloud',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--binary',type=Path,required=True)
    p.add_argument('--build-receipt',type=Path,help='Complete canonical build receipt matching the selected binary')
    p.add_argument('--depth',choices=['2000000','full'],default='2000000')
    p.add_argument('--experiment',type=Path,help='Explicit experiment; mandatory at full depth')
    p.add_argument('--inputs-receipt',type=Path,help='Full SHA256/size verification receipt for exactly the selected files')
    p.add_argument('--arc',type=Path,default=Path('/data/cellranger-arc-2.2.0/bin/cellranger-arc'))
    p.add_argument('--motifs',type=Path,required=True)
    p.add_argument('--r-library',type=Path,required=True,help='Isolated library containing pinned Presto 1.0.0')
    p.add_argument('--prepare-only',action='store_true')
    p.add_argument('--reference-run',type=Path,help='Reuse a complete, archived fresh reference arm with identical inputs, scripts and settings; record its original timing explicitly')
    a=p.parse_args()
    assert sorted(os.sched_getaffinity(0)) == list(range(16))
    with (a.cloud/'timing.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        root=prepare(a)
        if a.prepare_only:
            return
        env=os.environ.copy(); env.update(OPENBLAS_NUM_THREADS='8',OMP_NUM_THREADS='8')
        env.pop('OPENBLAS_CORETYPE',None)
        summary={'completed':False,'arms':{},'comparison_eligible':False}
        # Native first, reference second. A single observation; no performance distribution claim.
        for arm in ['native','reference']:
            try:
                if arm=='reference' and a.reference_run:
                    prior=json.loads((a.reference_run/'summary.json').read_text())
                    summary['arms'][arm]=dict(prior['arms'][arm],origin_root=str(a.reference_run.resolve()),timing_reused=True)
                    write(root/'summary.json',summary)
                    continue
                start=time.monotonic()
                results={}
                if arm=='native':
                    results['count']=run_command([str(a.binary),'count','--experiment',str(root/'experiment.csv'),
                        '--out-dir',str(root/'native')],root,'native_count',env)
                    results['regulatory']=run_command([str(a.binary),'analyze','regulatory','--input',
                        str(root/'native/analysis/run/analysis.h5mu'),'--out-dir',str(root/'native/analysis/regulatory'),
                        '--fasta',str(REF/'fasta/genome.fa'),'--gtf',str(REF/'genes/genes.gtf.gz'),
                        '--group-column','wnn_leiden','--threads','8','--links','yes',
                        '--marker-missing','finite','--marker-min-cells','3'],root,'native_regulatory',env)
                else:
                    results['arc']=run_command([str(a.arc),'count','--id=arc','--reference='+str(REF),
                        '--libraries='+str(root/'reference/libraries.csv'),'--create-bam=false',
                        '--disable-cell-annotation','--localcores=16','--localmem=120','--disable-ui'],
                        root/'reference','arc',env)
                    script=root/'scripts/pbmc_reference.R'
                    results['downstream']=run_command(['sudo','docker','run','--rm','--network','none',
                        '--cpuset-cpus','0-15','--user',f'{os.getuid()}:{os.getgid()}',
                        '-e','OPENBLAS_NUM_THREADS=1','-e','OMP_NUM_THREADS=1',
                        '-e','OPENBLAS_CORETYPE=Haswell',
                        '-e','R_LIBS_USER='+str(a.r_library),
                        '-v','/data:/data','-v','/usr/bin/time:/benchmark-time:ro',
                        '--entrypoint','/benchmark-time',R_IMAGE,
                        '-v','-o',str(root/'reference/downstream.process.time.txt'),'Rscript',
                        str(script),str(root/'reference/config.json')],root/'reference','downstream',env)
                summary['arms'][arm]={'completed':True,'steps':results,'wall_seconds':time.monotonic()-start}
            except Exception as e:
                summary['arms'][arm]={'completed':False,'error':str(e),'traceback':traceback.format_exc()}
            write(root/'summary.json',summary)
        summary['completed']=all(x['completed'] for x in summary['arms'].values())
        # Output audit must mark eligibility separately; process exit zero is insufficient.
        write(root/'summary.json',summary)
        if not summary['completed']:
            raise SystemExit(1)


if __name__=='__main__':
    main()
