#!/usr/bin/env python3
"""Wait for the local campaign, then compare full MEX outputs without timing contention."""
import argparse
import csv
import json
from pathlib import Path
import re
import subprocess
import sys
import time
import traceback


def dump(path, value):
    temp = path.with_suffix('.tmp')
    temp.write_text(json.dumps(value, indent=2)+'\n')
    temp.replace(path)


def cell_sets(root):
    result = {}
    for path in sorted(root.glob('Solo.out/GeneFull/filtered/EmptyDrops/**/emptydrops_results.tsv')):
        with path.open() as stream:
            rows = list(csv.DictReader(stream, delimiter='\t'))
        result['ordmag_primary'] = {r['barcode'] for r in rows if r['is_simple_cell'] == '1'}
        result['tail_fdr_passers'] = {r['barcode'] for r in rows if r['is_simple_cell'] != '1' and r['passes_fdr'] == '1'}
    path = root/'Solo.out/GeneFull/filtered/EmptyDrops/filtered_barcodes.txt'
    if path.exists():
        result['finalized'] = set(path.read_text().splitlines())
    return result


def timing(path):
    text = path.read_text()
    wall = next(line.split('):',1)[1].strip() for line in text.splitlines() if 'Elapsed (wall clock)' in line)
    seconds = 0.0
    for token in wall.split(':'):
        seconds=seconds*60+float(token)
    rss = int(re.search(r'Maximum resident set size \(kbytes\):\s*(\d+)', text).group(1))
    return dict(wall=wall, seconds=seconds, gnu_time_max_rss_kib=rss)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('campaign',type=Path)
    parser.add_argument('--resume-comparisons', action='store_true',
                        help='Reuse existing comparison results after checking their input paths; never repeat timed runs')
    parser.add_argument('--comparison-tool', type=Path,
                        help='Recorded replacement comparator; preserve the original frozen tool')
    args=parser.parse_args()
    root=args.campaign
    record=root/'validation'
    record.mkdir(exist_ok=args.resume_comparisons)
    status=record/'STATUS.json'
    if status.exists():
        stamp=time.strftime('%Y%m%dT%H%M%SZ',time.gmtime())
        (record/f'STATUS_before_resume_{stamp}.json').write_text(status.read_text())
    dump(status,dict(status='waiting_for_timed_queue'))
    try:
        while True:
            state=json.loads((root/'STATUS.json').read_text())
            if state['status']=='completed':
                break
            if state['status']=='failed':
                raise RuntimeError('Timed queue failed; preserve artifacts and diagnose before validation')
            time.sleep(30)
        if subprocess.run(['pgrep','-x','STAR'],stdout=subprocess.DEVNULL).returncode==0:
            raise RuntimeError('Another STAR benchmark is running; do not compete with it')
        old_roots={
            'catatac':Path('/data/catatac_gse288996/full_bench/catatac_trimodal_full_ambientfdr_20260617T110753Z/star_run'),
            'dogma':Path('/data/hiv_dogma_gse239916/star_four_arm_gene_benchmark/star_gene_yw8_recipe_20260617T171522Z'),
        }
        expected_reads={'catatac':164582702,'dogma':544325205}
        historical_seconds={'catatac':2163.20,'dogma':3873.0}
        report={}
        for name,old in old_roots.items():
            new=root/'runs'/name
            if name=='catatac':
                new=new/'star_run'
            observed=int(re.search(r'Number of input reads\s*\|\s*(\d+)',(new/'Log.final.out').read_text()).group(1))
            if observed!=expected_reads[name]:
                raise RuntimeError(f'{name}: expected {expected_reads[name]} full RNA reads, got {observed}')
            if 'ALL DONE!' not in (new/'Log.out').read_text():
                raise RuntimeError(f'{name} lacks ALL DONE')
            matrices=sorted({p.parent.relative_to(old) for p in old.rglob('matrix.mtx*') if p.name in {'matrix.mtx','matrix.mtx.gz'}})
            results=[]
            for i,relative in enumerate(matrices):
                dump(status,dict(status='comparing',dataset=name,matrix=str(relative)))
                output=record/f'{name}_mex_{i:02}.json'
                if args.resume_comparisons and output.exists():
                    saved=json.loads(output.read_text())
                    if saved['before']!=str(old/relative) or saved['after']!=str(new/relative):
                        raise RuntimeError(f'Existing comparison input mismatch: {output}')
                    results.append(saved)
                    continue
                cmd=[sys.executable,str(args.comparison_tool or root/'tools/compare_full_mex.py'),str(old/relative),str(new/relative),'--output',str(output)]
                log_path=record/f'{name}_mex_{i:02}.log'
                if log_path.exists() and args.resume_comparisons:
                    log_path=record/f'{name}_mex_{i:02}_resume_{time.time_ns()}.log'
                with log_path.open('x') as log:
                    subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
                results.append(json.loads(output.read_text()))
            cells={}
            before,after=cell_sets(old),cell_sets(new)
            for surface in before.keys() & after.keys():
                a,b=before[surface],after[surface]
                cells[surface]=dict(before=len(a),after=len(b),shared=len(a&b),
                                    lost=len(a-b),gained=len(b-a),jaccard=len(a&b)/len(a|b) if a|b else 1.0)
            timefile=root/'runs'/name/'logs'/('time_trimodal.log' if name=='catatac' else 'time_star_gene.log')
            measured=timing(timefile)
            measured['historical_runtime_ratio']=historical_seconds[name]/measured['seconds']
            resources=json.loads((root/'measurements'/name/'RESOURCE_SUMMARY.json').read_text())
            allocated=int(subprocess.check_output(['du','-s','-B1',str(root/'runs'/name)],text=True).split()[0])
            report[name]=dict(input_reads=observed,timing=measured,resource_summary=resources,
                              retained_output_allocated_bytes=allocated,cell_stages=cells,matrices=results)
            dump(record/'RESULTS.json',report)
        changed=sum(not (m['counts_equal'] and m['axes_equal']) for d in report.values() for m in d['matrices'])
        dump(status,dict(status='comparisons_complete',changed_matrices=changed,
                         interpretation='Differences are measured, not automatically accepted. Biological/QC review remains separate.'))
    except BaseException as error:
        dump(status,dict(status='failed',error=repr(error)))
        (record/'failure.txt').write_text(traceback.format_exc())
        raise


if __name__=='__main__':
    main()
