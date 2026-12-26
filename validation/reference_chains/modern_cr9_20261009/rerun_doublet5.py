#!/usr/bin/env python3
"""Corrected cloud R analyses: reuse completed counters, require five R runs."""
import argparse
import fcntl
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import traceback

import run_modern_reference as modern
from run_modern_reference import Q, HERE, R_IMAGE, read, sha, write

ROOT = Q/'reference-doublet5-20261009-v2'
modern.ROOT = ROOT
modern.PREFIX = 'results/e2e110-20261006/reference-doublet5-20261009-v2-control/'
modern.ORDER = {1:['zhao_CRISPRa'],2:['catatac','pbmc'],3:['hiv','dogmaplex']}
OLD = Q/'reference-modern-cr9-20261009-v1'
CASES = {1:[('zhao_CRISPRa','2000000'),('zhao_CRISPRa','full')],
         2:[('catatac','2000000'),('pbmc','full'),('catatac','full')],
         3:[('hiv','2000000'),('hiv','full'),('dogmaplex','2000000'),('dogmaplex','full')]}


class Corrected(modern.Campaign):
    def docker(self, base, script, label):
        library = str(Q/'reference-chains-control/parallel16-v1/R-library')+':'+str(Q/'reference-chains-control/mixtools/library')
        name = f'doublet5-w{self.worker}-{base.name.lower()}-{base.parent.name}-{label}'
        self.state['container'] = name
        return ['sudo','docker','run','--rm','--name',name,'--network','none',
                '--cpuset-cpus','0-15','--user',f'{os.getuid()}:{os.getgid()}',
                '-e','OPENBLAS_NUM_THREADS=1','-e','OMP_NUM_THREADS=1',
                '-e','OPENBLAS_CORETYPE=Haswell','-e','R_LIBS_USER='+library,
                '-v','/data:/data','-v','/usr/bin/time:/benchmark-time:ro',
                '--entrypoint','/benchmark-time',R_IMAGE,'-v','-o',
                str(base/(label+'.process.time.txt')),'Rscript',str(base/'scripts'/script),str(base/'config.json')]

    def old_base(self, sample, depth):
        if sample == 'pbmc':
            return Q/'reference-chains/full-parallel16-pbmc-reuse-v1'
        if sample == 'zhao_CRISPRa':
            return Q/'reference-modern-cr9-20261009-v3'/depth/sample
        return OLD/depth/sample

    def copy_config(self, sample, depth, base, origin):
        cfg = read(origin/'config.json')
        source_cfg = dict(cfg)
        scripts = base/'scripts'
        scripts.mkdir()
        for p in (HERE/'reference_scripts').glob('*.R'):
            shutil.copy2(p,scripts/p.name)
        cfg.update(output=str(base/'reference'),threads=16,doublet_runs=5,
                   doublet_aggregation='mean_score_pooled_artificial',
                   doublet_capture_policy='one_capture')
        if sample != 'pbmc':
            counter = base/'counters'
            cfg.update(matrix_h5=str(counter/'cr/outs/filtered_feature_bc_matrix.h5'),
                raw_matrix_h5=str(counter/'cr/outs/raw_feature_bc_matrix.h5'),
                arc_peaks=str(counter/'arc/outs/atac_peaks.bed'),
                fragments=str(counter/'arc/outs/atac_fragments.tsv.gz'),
                guide_calls=str(counter/'cr/outs/crispr_analysis/protospacer_calls_per_cell.csv'),
                feature_sets=str(counter/'feature_sets.json'),
                extension_script=str(scripts/'feature_reference.R'))
        designs = {}
        for key in ['guide_design','plate_map','compound_map','hash_pairs','hiv_state']:
            if key in cfg:
                p = Path(cfg[key]);target = base/(key+p.suffix)
                shutil.copy2(p,target);cfg[key]=str(target)
                designs[key]={'source':str(p),'sha256':sha(target)}
        write(base/'config.json',cfg)
        write(base/'analysis-plan.json',{'source_config':str(origin/'config.json'),
            'source_config_sha256':sha(origin/'config.json'),'original_config':source_cfg,
            'new_config':cfg,'designs':designs,'R_image':R_IMAGE,
            'script_sha256':{p.name:sha(p) for p in scripts.iterdir()},
            'counter_policy':'reuse completed independent counters; no MEX recreation',
            'doublet_policy':'five independent scDblFinder calls; mean real scores, pooled artificial scores, majority training membership, original R public threshold API',
            'high_MOI_SCEPTRE':'separate pending Zhao-only stage' if sample=='zhao_CRISPRa' else 'not applicable',
            'correctness_comparison_gate':'do not compare until required five-run R outputs pass audit'})
        return cfg

    def config(self, sample, depth, base, counter):
        # The original counter path is used only for DOGMA counters that have
        # not yet been generated. New MEX is never generated for a finished arm.
        cfg = super().config(sample,depth,base,counter)
        shutil.copy2(HERE/'reference_scripts/chain_preflight.R',base/'scripts/chain_preflight.R')
        self.run_command(self.docker(base,'chain_preflight.R','preflight'),base,'chain_preflight')
        self.state.pop('container',None)
        return cfg

    def repeat_R(self, sample, depth):
        origin = self.old_base(sample,depth)
        base = ROOT/depth/sample
        base.mkdir(parents=True,exist_ok=False)
        result = {'state':'preparing','sample':sample,'depth':depth,'steps':{},
                  'R_required_runs':5,'counter_origin':str(origin),
                  'counter_timings_reused':True,'MEX_recreated':False,
                  'scientific_agreement':'blocked_until_corrected_R_complete'}
        self.state['samples'].setdefault(sample,{})[depth]=result
        self.flush()
        try:
            assert shutil.disk_usage(Q).free > 30*(1<<30), 'insufficient archive headroom'
            if sample == 'pbmc':
                plan = read(origin/'plan.json')
                counter_seconds = plan['counter_timing_reused_seconds']
                assert counter_seconds > 0
                write(base/'counter-origin.json',{'source':str(origin),
                    'source_plan':plan,'receipt':read(origin/'counter-origin.json'),
                    'arc_seconds':counter_seconds,'MEX_recreated':False})
            else:
                counter = origin/'counters'
                assert read(counter/'cr.execution.json')['exit_code']==0
                assert read(counter/'arc.execution.json')['exit_code']==0
                # Hardlinks preserve existing matrices without recounting or
                # a duplicate disk allocation, and keep final archives complete.
                shutil.copytree(counter,base/'counters',copy_function=os.link,symlinks=True)
                for name in ['cr','arc']:
                    result['steps'][name]=read(counter/(name+'.execution.json'))
                write(base/'counter-origin.json',{'source':str(counter.resolve()),
                    'plan_sha256':sha(counter/'plan.json'),'copy_method':'hardlinks; symlinks retained',
                    'MEX_recreated':False})
                self.run_command([sys.executable,str(HERE/'audit_modern_reference.py'),
                                  str(base),'--counters-only'],base,'counter_audit')
                counter_seconds = sum(x['wall_seconds'] for x in result['steps'].values())
                counter_seconds += read(counter/'plan.json').get('adapter_seconds',0)
            self.copy_config(sample,depth,base,origin)
            self.run_command(self.docker(base,'chain_preflight.R','preflight'),base,'chain_preflight')
            script = 'pbmc_reference.R' if sample=='pbmc' else 'multiassay_reference.R'
            result['steps']['reference'] = self.run_command(self.docker(base,script,'reference'),base,'reference')
            self.state.pop('container',None)
            self.run_command([sys.executable,str(HERE/'audit_corrected_reference.py'),
                              str(base),'--sample',sample],base,'audit')
            result.update(state='functional_checks_passed',R_five_runs_verified=True,
                total_wall_seconds=counter_seconds+result['steps']['reference']['wall_seconds'],
                reused_counter_seconds=counter_seconds,
                timing_contract='sum of existing independently measured counters and fresh corrected full R; failed attempts excluded',
                scientific_agreement='ready_for_review_after_all_required_R_arms_pass')
        except Exception as exc:
            result.update(state='failed_preserved',error=str(exc),traceback=traceback.format_exc())
            print('FAILED',sample,depth,traceback.format_exc(),flush=True)
        write(base/'execution.json',result)
        self.flush()
        self.archive(base,sample,depth,result)
        return result['state']=='functional_checks_passed'

    def main(self):
        self.state['protocol'].update(fresh_counters=False,fresh_R=True,
            R_scDblFinder_runs=5,correctness_comparisons='held until all required corrected R analyses pass')
        try:
            self.update(state='waiting_for_host_lock')
            with (Q/'timing.lock').open('a') as lock:
                fcntl.flock(lock,fcntl.LOCK_EX)
                assert sorted(os.sched_getaffinity(0))==list(range(16))
                # The black-box five-call check was performed on worker1;
                # the same hashed helper and check receipt must be deployed here.
                check = read(HERE/'five-run-check-receipt.json')
                assert check['checks']['passed'] and check['helper_sha256']==sha(HERE/'reference_scripts/repeated_scdblfinder.R')
                self.state['five_run_preflight']=check
                self.state['software']=read(OLD/'status.json')['software']
                (ROOT/'software').mkdir(exist_ok=True)
                for p in (OLD/'software').glob('*-count-help.txt'):
                    shutil.copy2(p,ROOT/'software'/p.name)
                pilots={}
                for sample,depth in CASES[self.worker]:
                    # PBMC's v1 five-call run can pass the strict attribute
                    # check and is already executing. Reuse it only after the
                    # complete corrected output audit passes; do not rerun a
                    # successfully executed five-repeat reference merely due
                    # to the other assays' barcode-cache guard correction.
                    previous=Q/'reference-doublet5-20261009-v1'/depth/sample
                    if sample=='pbmc' and (previous/'execution.json').exists():
                        completed=read(previous/'execution.json')
                        if completed.get('state')=='functional_checks_passed':
                            from audit_corrected_reference import corrected
                            checked=corrected(previous,sample)
                            assert checked['passed']
                            self.state['samples'].setdefault(sample,{})[depth]={
                                **completed,'reused_corrected_R_origin':str(previous),
                                'five_run_reaudit':checked}
                            self.flush();continue
                    if depth=='full' and sample!='pbmc' and not pilots.get(sample):
                        self.state['samples'].setdefault(sample,{})[depth]={'state':'held_for_corrected_pilot'}
                        self.flush();continue
                    origin=self.old_base(sample,depth)
                    existing=(origin/'config.json').exists()
                    counters_ready=sample=='pbmc' or (origin/'counters/arc.execution.json').exists()
                    if existing and counters_ready:
                        ok=self.repeat_R(sample,depth)
                    elif sample=='dogmaplex' and not (origin/'counters').exists():
                        ok=self.attempt(sample,depth)
                    else:
                        raise RuntimeError(f'Existing counters require diagnosis, never recount automatically: {origin}')
                    if depth=='2000000':pilots[sample]=ok
                failed=[f'{sample}/{depth}' for sample,attempts in self.state['samples'].items()
                        for depth,r in attempts.items() if r['state']!='functional_checks_passed']
                self.update(state='finished_with_failures' if failed else 'functional_checks_passed',
                    failed_or_held=failed,ended_unix=time.time(),current=None)
        except Exception as exc:
            self.update(state='controller_failed',error=str(exc),traceback=traceback.format_exc())
            raise
        finally:
            self.done.set();self.flush()
            self.s3.upload_file(str(ROOT/'status.json'),modern.BUCKET,
                               modern.PREFIX+f'worker{self.worker}-status.json')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--worker',type=int,choices=[1,2,3],required=True)
    Corrected(p.parse_args().worker).main()
