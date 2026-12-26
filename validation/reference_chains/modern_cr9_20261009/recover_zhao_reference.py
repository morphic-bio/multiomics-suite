#!/usr/bin/env python3
"""Fresh R pilot retry on validated CR9/ARC2.2 counts, then fresh full counts/R."""
import fcntl
import json
import os
from pathlib import Path
import subprocess
import time
import traceback
import run_modern_reference as campaign

campaign.ROOT = campaign.Q/'reference-modern-cr9-20261009-v3'
campaign.PREFIX = 'results/e2e110-20261006/reference-modern-cr9-20261009-v3-control/'
ORIGIN = campaign.Q/'reference-modern-cr9-20261009-v1'
SAMPLE = 'zhao_CRISPRa'


class Recovery(campaign.Campaign):
    def retry_pilot(self):
        source = ORIGIN/'2000000'/SAMPLE
        base = campaign.ROOT/'2000000'/SAMPLE
        base.mkdir(parents=True, exist_ok=False)
        (base/'counters').symlink_to(source/'counters', target_is_directory=True)
        old_status = campaign.read(ORIGIN/'status.json')
        old_result = old_status['samples'][SAMPLE]['2000000']
        assert campaign.read(source/'counter-audit.json')['passed']
        self.state['software'] = old_status['software']
        for name, binary in campaign.PROGRAMS.items():
            banner = subprocess.check_output([str(binary),'--version'],text=True).strip()
            assert campaign.VERSIONS[name] in banner
        software = campaign.ROOT/'software'
        software.mkdir()
        for name in ['cr','arc']:
            (software/(name+'-count-help.txt')).write_text((ORIGIN/'software'/(name+'-count-help.txt')).read_text())
        result = {'state':'running_R_retry', 'sample':SAMPLE, 'depth':'2000000',
                  'counter_origin':str(source/'counters'),
                  'counter_archive':old_result['archive'],
                  'counter_timings_reused':True, 'fresh_R_from_start':True,
                  'steps':{k:old_result['steps'][k] for k in ['cr','arc']},
                  'reason':'Signac could not reduce mixed nonempty and empty cluster peak returns; handle empty groups explicitly with public APIs'}
        self.state['samples'][SAMPLE] = {'2000000':result}
        self.flush()
        try:
            self.config(SAMPLE,'2000000',base,source/'counters')
            container = 'modern-cr9-w1-zhao-crispra-r-retry-v3'
            library = str(campaign.Q/'reference-chains-control/parallel16-v1/R-library')+':'+str(campaign.Q/'reference-chains-control/mixtools/library')
            argv = ['sudo','docker','run','--rm','--name',container,'--network','none','--cpuset-cpus','0-15',
                '--user',f'{os.getuid()}:{os.getgid()}', '-e','OPENBLAS_NUM_THREADS=1','-e','OMP_NUM_THREADS=1',
                '-e','OPENBLAS_CORETYPE=Haswell','-e','R_LIBS_USER='+library,
                '-v','/data:/data','-v','/usr/bin/time:/benchmark-time:ro',
                '--entrypoint','/benchmark-time',campaign.R_IMAGE,'-v','-o',str(base/'reference.process.time.txt'),
                'Rscript',str(base/'scripts/multiassay_reference.R'),str(base/'config.json')]
            self.state['container'] = container
            result['steps']['reference'] = self.run_command(argv,base,'reference')
            self.state.pop('container',None)
            self.run_command(['/usr/bin/python3',str(campaign.HERE/'audit_modern_reference.py'),str(base)],base,'audit')
            result.update(state='functional_checks_passed',
                          total_wall_seconds=sum(v['wall_seconds'] for v in result['steps'].values()),
                          timing_contract='Sum of retained independently timed fresh counters and fresh R retry; not a single uninterrupted attempt',
                          scientific_agreement='requires_matched_review')
        except Exception as exc:
            result.update(state='failed_preserved',error=str(exc),traceback=traceback.format_exc())
        campaign.write(base/'execution.json',result)
        self.archive(base,SAMPLE,'2000000',result)
        return result['state']=='functional_checks_passed'

    def main(self):
        try:
            self.wait_native()
            with (campaign.Q/'timing.lock').open('a') as lock:
                fcntl.flock(lock,fcntl.LOCK_EX)
                self.update(state='retrying_R_pilot', prior_campaign=str(ORIGIN),
                            empty_peak_regression_check=campaign.read(campaign.ROOT/'peak-merge-check.json'))
                if self.retry_pilot():
                    self.attempt(SAMPLE,'full')
                else:
                    self.state['samples'][SAMPLE]['full'] = {'state':'held_for_pilot_diagnosis'}
            passed = self.state['samples'][SAMPLE]['full']['state']=='functional_checks_passed'
            self.update(state='finished' if passed else 'finished_with_failures',ended_unix=time.time())
        except Exception as exc:
            self.update(state='controller_failed',error=str(exc),traceback=traceback.format_exc())
            raise
        finally:
            self.done.set()
            self.flush()
            self.s3.upload_file(str(campaign.ROOT/'status.json'),campaign.BUCKET,campaign.PREFIX+'worker1-status.json')


if __name__=='__main__':
    Recovery(1).main()
