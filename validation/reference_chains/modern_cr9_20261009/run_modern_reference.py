#!/usr/bin/env python3
"""Fresh CR9/ARC2.2 reference pilots and full controls on dedicated cloud hosts."""
import argparse
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import threading
import time
import traceback

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'reference_scripts'))
from reference_utils import REF, R_IMAGE, sections, sha, write
from prepare_modern_counts import prepare, GEX_REF

Q = Path('/data/cloud_e2e_110_20261006')
ROOT = Q / 'reference-modern-cr9-20261009-v1'
BUCKET = os.environ.get('REFERENCE_BUCKET', '')  # the S3 bucket of the campaign
PREFIX = 'results/e2e110-20261006/reference-modern-cr9-20261009-control/'
PROGRAMS = {'cr': Path('/data/cellranger-9.0.1/bin/cellranger'),
            'arc': Path('/data/cellranger-arc-2.2.0/bin/cellranger-arc')}
VERSIONS = {'cr': '9.0.1', 'arc': '2.2.0'}
ORDER = {1: ['zhao_CRISPRa'], 2: ['catatac'], 3: ['hiv', 'dogmaplex']}
SCRIPTS = ['multiassay_reference.R', 'feature_reference.R',
           'single_resolution_clustering.R', 'bounded_atac_markers.R', 'combine_peak_groups.R',
           'repeated_scdblfinder.R']


def read(path):
    return json.loads(path.read_text())


class Campaign:
    def __init__(self, worker):
        import boto3
        self.worker = worker
        self.s3 = boto3.client('s3')
        self.guard = threading.RLock()
        self.state = {'worker': worker, 'state': 'starting', 'samples': {},
                      'started_unix': time.time(), 'order': ORDER[worker],
                      'protocol': {'Cell_Ranger': '9.0.1', 'ARC': '2.2.0',
                                   'physical_cores': 16, 'secondary_analysis': True,
                                   'BAM': False, 'cell_annotation': False,
                                   'CRISPR_min_UMI': 3, 'DOGMA_CellTag_min_UMI': 1,
                                   'fresh_counters': True, 'fresh_R': True,
                                   'pilot_then_full': True}}
        self.done = threading.Event()
        ROOT.mkdir(parents=True, exist_ok=True)
        assert not (ROOT / 'status.json').exists(), 'fresh campaign only'
        self.flush()
        threading.Thread(target=self.heartbeat, daemon=True).start()

    def flush(self):
        with self.guard:
            self.state['updated_unix'] = time.time()
            write(ROOT / 'status.json', self.state)

    def update(self, **values):
        with self.guard:
            self.state.update(values)
            self.flush()

    def heartbeat(self):
        while not self.done.wait(20):
            self.flush()
            try:
                with self.guard:
                    content = json.dumps(self.state).encode()
                self.s3.put_object(Bucket=BUCKET,
                    Key=PREFIX + f'worker{self.worker}-status.json', Body=content)
            except Exception as exc:
                print('STATUS UPLOAD', str(exc), flush=True)

    def wait_native(self):
        version = 'v1' if self.worker == 3 else 'v2'
        native = Q / ('native-other-20261009-' + version)
        self.update(state='waiting_for_native_and_review')
        while True:
            status = read(native / 'status.json')
            review_path = native / 'review/status.json'
            review = read(review_path) if review_path.exists() else {}
            if status['state'] in ['completed_pending_review', 'finished_with_failures'] and review.get('state') in ['functional_checks_passed', 'review_required', 'finished_with_failures']:
                self.update(native_predecessor={'root': str(native), 'state': status['state'],
                                              'review': review['state']})
                return
            time.sleep(20)

    def fetch_archive(self, receipt, label):
        dest = ROOT / 'software' / label
        dest.parent.mkdir(exist_ok=True)
        if not dest.exists():
            tmp = dest.with_suffix(dest.suffix + '.part')
            self.s3.download_file(BUCKET, receipt['key'], str(tmp))
            assert tmp.stat().st_size == receipt['bytes'] and sha(tmp) == receipt['sha256'], label
            tmp.rename(dest)
        else:
            assert dest.stat().st_size == receipt['bytes'] and sha(dest) == receipt['sha256'], label
        return dest

    def setup(self):
        self.update(state='installing_and_verifying')
        runtime = json.loads(self.s3.get_object(Bucket=BUCKET, Key=PREFIX+'runtimes.json')['Body'].read())
        for name, binary in PROGRAMS.items():
            if not binary.exists():
                archive = self.fetch_archive(runtime[name], runtime[name]['filename'])
                subprocess.run(['tar', '-xf', str(archive), '-C', '/data', '--no-same-owner'], check=True)
            banner = subprocess.check_output([str(binary), '--version'], text=True).strip()
            assert VERSIONS[name] in banner, (name, banner)
            help_text = subprocess.check_output([str(binary), 'count', '--help'], text=True)
            (ROOT/'software'/(name+'-count-help.txt')).write_text(help_text)
            for flag in ['--create-bam', '--localcores', '--localmem']:
                assert flag in help_text, (name, flag)
            if name == 'cr':
                assert '--min-crispr-umi' in help_text and '--include-introns' in help_text
            self.state.setdefault('software', {})[name] = {'version_output': banner, 'archive': runtime[name]}
        inputs = json.loads(self.s3.get_object(Bucket=BUCKET, Key=PREFIX+'pilot-inputs.json')['Body'].read())
        for sample in ORDER[self.worker]:
            if sample in inputs:
                assert not (Q/'ladder/inputs/2000000'/sample).exists(), 'do not overwrite existing pilot inputs'
                archive = self.fetch_archive(inputs[sample], sample+'-frozen-2M.tar')
                subprocess.run(['tar', '-xf', str(archive), '-C', '/', '--no-same-owner'], check=True)
        subprocess.run(['sudo', 'docker', 'image', 'inspect', R_IMAGE], stdout=subprocess.DEVNULL, check=True)
        assert sorted(os.sched_getaffinity(0)) == list(range(16))
        self.state['hardware'] = json.loads(subprocess.check_output(['lscpu', '-J'], text=True))
        self.state['script_sha256'] = {p.name: sha(p) for p in (HERE/'reference_scripts').iterdir() if p.is_file()}
        self.flush()

    def run_command(self, argv, root, name):
        record = {'argv': argv, 'cwd': str(root), 'started_unix': time.time(),
                  'affinity': sorted(os.sched_getaffinity(0))}
        write(root/(name+'.command.json'), record)
        self.update(state='running', current={'root': str(root), 'step': name, 'started_unix': time.time()})
        start = time.monotonic()
        env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='16', MKL_NUM_THREADS='1')
        with (root/(name+'.log')).open('w') as log:
            process = subprocess.Popen(['/usr/bin/time', '-v', '-o', str(root/(name+'.time.txt')),
                                        *argv], cwd=root, env=env, stdout=log, stderr=subprocess.STDOUT)
            self.state['current']['pid'] = process.pid
            self.flush()
            rc = process.wait()
        record.update(exit_code=rc, wall_seconds=time.monotonic()-start, ended_unix=time.time())
        write(root/(name+'.execution.json'), record)
        if rc:
            raise RuntimeError(f'{name} exited {rc}; see {root}/{name}.log')
        return record

    def config(self, sample, depth, base, counter):
        origin = Q/'reference-chains'/f'full-parallel16-worker{self.worker}-v3'/sample/'analysis'/sample/'config.json'
        cfg = read(origin)
        scriptdir = base/'scripts'
        scriptdir.mkdir()
        for name in SCRIPTS:
            shutil.copyfile(HERE/'reference_scripts'/name, scriptdir/name)
        cfg.update(output=str(base/'reference'), threads=16,
            doublet_runs=5, doublet_aggregation='mean_score_pooled_artificial',
            doublet_capture_policy='one_capture',
            matrix_h5=str(counter/'cr/outs/filtered_feature_bc_matrix.h5'),
            raw_matrix_h5=str(counter/'cr/outs/raw_feature_bc_matrix.h5'),
            arc_peaks=str(counter/'arc/outs/atac_peaks.bed'),
            fragments=str(counter/'arc/outs/atac_fragments.tsv.gz'),
            guide_calls=str(counter/'cr/outs/crispr_analysis/protospacer_calls_per_cell.csv'),
            feature_sets=str(counter/'feature_sets.json'),
            extension_script=str(scriptdir/'feature_reference.R'))
        designs = {}
        for key in ['guide_design', 'plate_map', 'compound_map', 'hash_pairs', 'hiv_state']:
            if key in cfg:
                source = Path(cfg[key])
                target = base/(key+source.suffix)
                shutil.copyfile(source, target)
                cfg[key] = str(target)
                designs[key] = {'source': str(source), 'sha256': sha(target)}
        write(base/'config.json', cfg)
        write(base/'analysis-plan.json', {'config_template': str(origin), 'template_sha256': sha(origin),
            'counter_origin': str(counter), 'counter_plan_sha256': sha(counter/'plan.json'),
            'depth': depth, 'designs': designs, 'script_sha256': {p.name: sha(p) for p in scriptdir.iterdir()},
            'physical_core_budget': 16, 'R_image': R_IMAGE,
            'scope': 'Original Seurat/Signac/scDblFinder/chromVAR/dsb/MULTIseqDemux/Mixscape as applicable; independent vendor calls',
            'high_MOI_SCEPTRE': ('Zhao CRISPRa only: matching native and original-R follow-up; not included in this reference-chain timing'
                                if sample == 'zhao_CRISPRa' else 'Not applicable to this assay in the current benchmark')})
        return cfg

    def attempt(self, sample, depth):
        base = ROOT/depth/sample
        base.mkdir(parents=True, exist_ok=False)
        result = {'state': 'preparing', 'sample': sample, 'depth': depth, 'steps': {}}
        with self.guard:
            self.state['samples'].setdefault(sample, {})[depth] = result
        self.update(state='preparing', current={'sample': sample, 'depth': depth})
        try:
            if depth == 'full':
                experiment = Q/'reference-chains'/f'full-parallel16-worker{self.worker}-v3'/sample/'experiment.csv'
                receipt = Q/'full-depth-staging'/sample/'download.json'
            else:
                experiment = Q/('native-stages-v2' if sample == 'catatac' else 'other-native-stages-v1/'+sample)/'experiment.csv'
                receipt = None
            counter = base/'counters'
            plan = prepare(Q, sample, counter, depth=depth, experiment=experiment, inputs_receipt=receipt)
            floor = 3 if sample in ['catatac','zhao_CRISPRa'] else 1 if sample == 'dogmaplex' else None
            plan.update(CRISPR_min_UMI=floor, guide_floor_scope='CRISPR guides' if floor == 3 else 'CellTag' if floor == 1 else 'not_applicable',
                        software=self.state['software'], fresh_output=True, reused_counter_timings=False)
            write(counter/'plan.json', plan)
            commands = {
                'cr': [str(PROGRAMS['cr']), 'count', '--id=cr', '--transcriptome='+GEX_REF,
                       '--libraries='+str(counter/'cr_libraries.csv'), '--feature-ref='+str(counter/'features.csv'),
                       '--chemistry=ARC-v1', '--include-introns=true'],
                'arc': [str(PROGRAMS['arc']), 'count', '--id=arc', '--reference='+str(REF),
                        '--libraries='+str(counter/'arc_libraries.csv')]}
            if floor is not None:
                commands['cr'].append('--min-crispr-umi='+str(floor))
            for name in ['cr','arc']:
                argv = commands[name]+['--create-bam=false', '--localcores=16', '--localmem=120', '--disable-ui']
                help_text = (ROOT/'software'/(name+'-count-help.txt')).read_text()
                if '--disable-cell-annotation' in help_text:
                    argv.append('--disable-cell-annotation')
                result['steps'][name] = self.run_command(argv, counter, name)
                versions = read(counter/name/'_versions')
                assert VERSIONS[name] in json.dumps(versions), (name, versions)
                result['steps'][name]['reported_versions'] = versions
                write(base/'execution.json', result)
            write(counter/'summary.json', {'completed': True, 'steps': result['steps']})
            self.run_command([sys.executable, str(HERE/'audit_modern_reference.py'), str(base), '--counters-only'], base, 'counter_audit')
            cfg = self.config(sample, depth, base, counter)
            container = f'modern-cr9-w{self.worker}-{sample.lower()}-{depth}'
            library = str(Q/'reference-chains-control/parallel16-v1/R-library')+':'+str(Q/'reference-chains-control/mixtools/library')
            argv = ['sudo','docker','run','--rm','--name',container,'--network','none','--cpuset-cpus','0-15',
                '--user',f'{os.getuid()}:{os.getgid()}', '-e','OPENBLAS_NUM_THREADS=1','-e','OMP_NUM_THREADS=1',
                '-e','OPENBLAS_CORETYPE=Haswell','-e','R_LIBS_USER='+library,
                '-v','/data:/data','-v','/usr/bin/time:/benchmark-time:ro',
                '--entrypoint','/benchmark-time',R_IMAGE,'-v','-o',str(base/'reference.process.time.txt'),
                'Rscript',str(base/'scripts/multiassay_reference.R'),str(base/'config.json')]
            self.state['container'] = container
            result['steps']['reference'] = self.run_command(argv, base, 'reference')
            self.state.pop('container', None)
            self.run_command([sys.executable, str(HERE/'audit_modern_reference.py'), str(base)], base, 'audit')
            result.update(state='functional_checks_passed',
                total_wall_seconds=sum(x['wall_seconds'] for x in result['steps'].values())+plan.get('adapter_seconds',0),
                adapter_seconds=plan.get('adapter_seconds',0), scientific_agreement='requires_matched_review')
        except Exception as exc:
            result.update(state='failed_preserved', error=str(exc), traceback=traceback.format_exc())
            print('FAILED', sample, depth, traceback.format_exc(), flush=True)
        write(base/'execution.json', result)
        self.flush()
        self.archive(base, sample, depth, result)
        return result['state'] == 'functional_checks_passed'

    def archive(self, base, sample, depth, result):
        self.update(state='archiving', current={'sample': sample, 'depth': depth})
        archive = ROOT/(sample+'-'+depth+'.tar.gz')
        subprocess.run(['tar','-czf',str(archive),'-C',str(base.parent),sample], check=True)
        digest = sha(archive)
        key = f'results/e2e110-20261006/{ROOT.name}/worker{self.worker}/{archive.name}'
        self.s3.upload_file(str(archive), BUCKET, key, ExtraArgs={'Metadata': {'sha256': digest}})
        response = self.s3.get_object(Bucket=BUCKET, Key=key)['Body']
        check = hashlib.sha256()
        for chunk in response.iter_chunks(8<<20):
            check.update(chunk)
        assert check.hexdigest() == digest
        result['archive'] = {'uri': f's3://{BUCKET}/{key}', 'sha256': digest,
                             'readback_sha256': check.hexdigest(), 'bytes': archive.stat().st_size}
        write(base/'archive.json', result['archive'])
        self.flush()

    def main(self):
        try:
            self.wait_native()
            self.update(state='waiting_for_host_lock')
            with (Q/'timing.lock').open('a') as lock:
                fcntl.flock(lock, fcntl.LOCK_EX)
                self.setup()
                for sample in ORDER[self.worker]:
                    if self.attempt(sample, '2000000'):
                        self.attempt(sample, 'full')
                    else:
                        self.state['samples'][sample]['full'] = {'state': 'held_for_pilot_diagnosis'}
                        self.flush()
            self.update(state='finished', ended_unix=time.time())
        except Exception as exc:
            self.update(state='controller_failed', error=str(exc), traceback=traceback.format_exc())
            raise
        finally:
            self.done.set()
            self.flush()
            self.s3.upload_file(str(ROOT/'status.json'), BUCKET, PREFIX+f'worker{self.worker}-status.json')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--worker', type=int, choices=[1,2,3], required=True)
    args = parser.parse_args()
    Campaign(args.worker).main()
