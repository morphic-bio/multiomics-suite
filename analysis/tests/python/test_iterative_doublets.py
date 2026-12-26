"""Planted GEX doublets, reproducibility, input validation, all-modality filtering, the default method and unscored cells."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.metrics import roc_auc_score

exe, base = sys.argv[1:3]
Path(base).mkdir(parents=True, exist_ok=True)
md.set_options(pull_on_update=False)

def output_directory(base, keep_name):
    """A temporary directory, or with MSA_KEEP_TEST_OUTPUT=1 a fixed, fresh one kept for comparison."""
    import contextlib, os, shutil
    if os.environ.get('MSA_KEEP_TEST_OUTPUT') == '1':
        fixed = Path(base) / keep_name
        if fixed.exists():
            shutil.rmtree(fixed)
        fixed.mkdir(parents=True)
        return contextlib.nullcontext(str(fixed))
    return tempfile.TemporaryDirectory(dir=base)

with output_directory(base, 'kept') as tmp:
    root=Path(tmp)
    rng=np.random.default_rng(719)
    n=400; g=100
    cell_type=np.repeat([0,1],n//2)
    means=np.full((n,g),.4)
    means[cell_type==0,:30]=7
    means[cell_type==1,30:60]=7
    means*=rng.lognormal(0,.3,n)[:,None]
    singlets=rng.poisson(means)
    doublets=singlets[rng.choice(n//2,40)]+singlets[n//2+rng.choice(n//2,40)]
    x=sparse.csr_matrix(np.vstack([singlets,doublets]),dtype=np.float32)
    obs=pd.DataFrame(index=[f'c{i}' for i in range(x.shape[0])])
    var=pd.DataFrame(index=[f'g{i}' for i in range(g)])
    a=ad.AnnData(x,obs=obs,var=var)
    a.layers['counts']=a.X.copy()
    a.write_h5ad(root/'input.h5ad')
    common=[exe,'op','iterative-xgb','--input',str(root/'input.h5ad'),'--seed','17',
            '--doublet-rate','0.1','--max-rounds','60']
    scores=[]
    for threads in (1,4):
        p=subprocess.run(common+['--threads',str(threads),'--out',str(root/f'scores{threads}.tsv'),
                                '--diagnostics-prefix',str(root/f'diag{threads}')],capture_output=True,text=True)
        assert p.returncode==0,p.stderr
        rec=json.loads(p.stdout)
        t=pd.read_csv(root/f'scores{threads}.tsv',sep='\t')
        assert list(t.cell)==list(obs.index)
        assert np.isfinite(t.doublet_score).all()
        y=np.arange(len(t))>=n
        assert roc_auc_score(y,t.doublet_score)>.95
        assert t.predicted_doublet[y].mean()>.8
        assert t.predicted_doublet[~y].mean()<.15
        sim=pd.read_csv(root/f'diag{threads}.simulated.tsv',sep='\t')
        assert (sim.parent_a!=sim.parent_b).all()
        assert .18<sim.poisson_resampled.mean()<.32
        # The default averages five runs; each run's passes are recorded under its number.
        assert rec['xgboost_threads']==1 and rec['bootstrap_enabled'] and rec['runs']['n_runs']==5
        for one in rec['runs']['per_run'].values():
            assert len(one['passes'])==4
            assert one['passes']['1']['n_training_real']==len(obs)-one['bootstrap']['excluded_real']
            for value in one['passes'].values():
                assert value['threshold_selection']['n_training_real']==value['n_training_real']
        scores.append(t)
    assert np.array_equal(scores[0].doublet_score,scores[1].doublet_score)
    assert np.array_equal(scores[0].predicted_doublet,scores[1].predicted_doublet)
    # Run averaging. One run is the single-run method, with its record unchanged; five runs (the
    # default) repeat exactly, start with that single run, and score each cell by the mean of the
    # single runs at the recorded seeds.
    def averaged(name,runs,seed=17):
        cmd=common.copy();cmd[cmd.index('--seed')+1]=str(seed)
        p=subprocess.run(cmd+['--threads','4','--out',str(root/name),'--doublet-runs',str(runs)],capture_output=True,text=True)
        assert p.returncode==0,p.stderr
        return json.loads(p.stdout),pd.read_csv(root/name,sep='\t',float_precision='round_trip')
    single_rec,single=averaged('runs1.tsv',1)
    assert 'runs' not in single_rec and len(single_rec['passes'])==4 and single_rec['seed']==17
    five_rec,five=averaged('runs5.tsv',5)
    averaged('runs5_again.tsv',5)
    assert (root/'runs5.tsv').read_bytes()==(root/'runs5_again.tsv').read_bytes()==(root/'scores4.tsv').read_bytes()
    per_run=five_rec['runs']['per_run']
    assert five_rec['runs']['n_runs']==5 and list(per_run)==['1','2','3','4','5'] and five_rec['seed']==17
    run_seeds=[per_run[k]['seed'] for k in per_run]
    assert run_seeds[0]==17 and len(set(run_seeds))==5
    assert per_run['1']['n_predicted_doublets']==single_rec['n_predicted_doublets']
    assert per_run['1']['threshold']==single_rec['threshold'] and per_run['1']['passes']==single_rec['passes']
    total=np.zeros(len(five))
    for k,run_seed in zip(per_run,run_seeds):
        one_rec,one=averaged(f'runs5_member{k}.tsv',1,run_seed)
        assert one_rec['n_predicted_doublets']==per_run[k]['n_predicted_doublets']
        total+=one.doublet_score.to_numpy()
    assert np.array_equal(total/5,five.doublet_score.to_numpy())
    assert not np.array_equal(five.doublet_score,single.doublet_score)
    assert five.doublet_score[five.predicted_doublet].min()>five.doublet_score[~five.predicted_doublet].max()
    assert five_rec['n_predicted_doublets']==int(five.predicted_doublet.sum())
    assert roc_auc_score(y,five.doublet_score)>.95 and five.predicted_doublet[y].mean()>.8
    for bad_runs in ('0','26'):
        p=subprocess.run(common+['--out',str(root/'bad.tsv'),'--doublet-runs',bad_runs],capture_output=True,text=True)
        assert p.returncode!=0 and 'between 1 and 25' in p.stderr,p.stderr
    for name,change in [('negative',-1),('fractional',.5),('nonfinite',np.nan)]:
        bad=a.copy();bad.X.data[0]=change;bad.layers['counts']=bad.X.copy();bad.write_h5ad(root/f'{name}.h5ad')
        cmd=common.copy();cmd[cmd.index('--input')+1]=str(root/f'{name}.h5ad')
        p=subprocess.run(cmd+['--out',str(root/'bad.tsv')],capture_output=True,text=True)
        assert p.returncode!=0 and 'integer counts' in p.stderr,p.stderr
    guide=ad.AnnData(sparse.csr_matrix(np.ones((len(obs),2),dtype=np.float32)),obs=obs.copy(),var=pd.DataFrame(index=['guideA','guideB']))
    protein=guide.copy();protein.var_names=['CD3','CD19']
    m=md.MuData({'rna':a,'guide':guide,'protein':protein});m.obs=obs.copy()
    m.obs['doublet_probability']=.99;m['guide'].obs['doublet_probability']=.99
    m.write_h5mu(root/'input.h5mu')
    run=[exe,'run','--input-h5mu',str(root/'input.h5mu'),'--out-dir',str(root/'run'),
         '--doublets','iterative-xgb','--doublet-rate','0.1','--seed','17','--threads','4',
         '--cell-filter','none','--rna-hvg','none','--rna-reduction','none','--atac-reduction','none',
         '--peak-calling','none','--tile-matrix','no','--gene-activity','none','--joint','none','--markers','none','--umap','no','--protein-norm','none']
    p=subprocess.run(run,capture_output=True,text=True);assert p.returncode==0,p.stderr
    output=md.read_h5mu(root/'run/analysis.h5mu')
    assert set(output.mod)==set(m.mod)
    all_calls=pd.read_csv(root/'run/tables/cells_doublet_scoring.tsv',sep='\t').set_index('barcode')
    keep=all_calls.index[~all_calls.predicted_doublet.astype(bool)]
    assert 0<len(keep)<len(obs)
    assert list(output.obs_names)==list(keep)
    assert all(list(v.obs_names)==list(keep) for v in output.mod.values())
    assert np.array_equal(output['protein'].X.toarray(),protein[keep].X.toarray())
    assert 'doublet_probability' not in output.obs
    assert all('doublet_probability' not in v.obs for v in output.mod.values())
    rec=json.loads((root/'run/run_record.json').read_text())
    assert rec['results']['doublets']['stage']=='pre-qc'
    assert rec['results']['doublets']['n_scoring_input_cells']==len(obs)
    # The same through the pipeline: the default is five runs, recorded with their seeds and call
    # counts and identical when repeated; one run is recorded as a single run.
    def with_runs(name,runs):
        cmd=run.copy();cmd[cmd.index('--out-dir')+1]=str(root/name)
        p=subprocess.run(cmd+['--doublet-runs',str(runs)],capture_output=True,text=True);assert p.returncode==0,p.stderr
        record=json.loads((root/name/'run_record.json').read_text())
        return record,(root/name/'tables/cells_doublet_scoring.tsv').read_bytes()
    assert rec['params']['resolved']['doublet_runs']==5
    capture,=rec['results']['doublets']['per_capture'].values()
    assert capture['runs']['n_runs']==5 and len({v['seed'] for v in capture['runs']['per_run'].values()})==5
    assert all('n_predicted_doublets' in v for v in capture['runs']['per_run'].values())
    assert capture['n_predicted_doublets']==rec['results']['doublets']['n_predicted_doublets']
    five_table=(root/'run/tables/cells_doublet_scoring.tsv').read_bytes()
    assert with_runs('run_runs5',5)[1]==five_table
    one_record,one_table=with_runs('run_runs1',1)
    assert one_table!=five_table and one_record['params']['resolved']['doublet_runs']==1
    one_capture,=one_record['results']['doublets']['per_capture'].values()
    assert 'runs' not in one_capture and len(one_capture['passes'])==4
    assert one_capture['seed']==capture['runs']['per_run']['1']['seed']
    assert one_capture['n_predicted_doublets']==capture['runs']['per_run']['1']['n_predicted_doublets']
    p=subprocess.run([x if x!='iterative-xgb' else 'scrublet' for x in run]+['--doublet-runs','3'],capture_output=True,text=True)
    assert p.returncode!=0 and '--doublet-runs requires iterative-xgb' in p.stderr,p.stderr
    # With no doublet option the method is iterative-xgb with five runs: the record says so, and
    # every table and every array of the object equals those of the run that names both.
    def outputs(name):
        import hashlib,h5py
        found={t.name:t.read_bytes() for t in (root/name/'tables').iterdir() if t.name!='stage_timings.tsv'}
        def visit(key,item):
            if isinstance(item,h5py.Dataset) and 'uns/analysis' not in key:
                value=item[()]
                found['object:'+key]=(str(item.shape),str(item.dtype),hashlib.sha256(
                    value.tobytes() if isinstance(value,np.ndarray) and value.dtype.kind!='O' else repr(np.asarray(value).tolist()).encode()).hexdigest())
        with h5py.File(root/name/'analysis.h5mu','r') as f: f.visititems(visit)
        return found
    def without_method(argv,name):
        cmd=[x for i,x in enumerate(argv) if x!='--doublets' and argv[i-1]!='--doublets']
        assert len(cmd)==len(argv)-2 and 'iterative-xgb' not in cmd
        cmd[cmd.index('--out-dir')+1]=str(root/name);return cmd
    p=subprocess.run(without_method(run,'run_default'),capture_output=True,text=True);assert p.returncode==0,p.stderr
    default_rec=json.loads((root/'run_default/run_record.json').read_text())
    assert 'doublets' not in default_rec['params']['command_line_options']
    assert 'doublet-runs' not in default_rec['params']['command_line_options']
    resolved=default_rec['params']['resolved']
    assert resolved['doublets']=='iterative-xgb' and resolved['doublet_runs']==5 and resolved['doublet_stage']=='pre-qc'
    assert default_rec['results']['doublets']['n_unscored_cells']==0
    assert default_rec['results']['doublets']['n_unscored_zero_count_cells']==0
    named,default=outputs('run_runs5'),outputs('run_default')
    assert 'cells_doublet_scoring.tsv' in named and any(k.startswith('object:') for k in named)
    assert named.keys()==default.keys() and all(named[k]==default[k] for k in named)
    assert outputs('run_runs1')['cells_doublet_scoring.tsv']!=default['cells_doublet_scoring.tsv']
    # The earlier default stays selectable, and it is a different method.
    cmd=[x if x!='iterative-xgb' else 'scrublet' for x in run];cmd[cmd.index('--out-dir')+1]=str(root/'run_scrublet')
    p=subprocess.run(cmd,capture_output=True,text=True);assert p.returncode==0,p.stderr
    scrublet_rec=json.loads((root/'run_scrublet/run_record.json').read_text())
    assert scrublet_rec['params']['resolved']['doublets']=='scrublet' and 'doublet_runs' not in scrublet_rec['params']['resolved']
    assert 'doublets_scrublet_rna' in (root/'run_scrublet/tables/stage_timings.tsv').read_text()
    assert not (root/'run_scrublet/tables/cells_doublet_scoring.tsv').exists()
    # Options the earlier default took without a method now name it.
    for extra,message in [(['--doublet-modality','atac'],'--doublet-modality atac requires --doublets scrublet'),
                          (['--doublet-threshold','gmm'],'requires --doublets scrublet')]:
        cmd=without_method(run,'never')+extra
        p=subprocess.run(cmd,capture_output=True,text=True)
        assert p.returncode!=0 and message in p.stderr and not (root/'never').exists(),p.stderr
    # An input without RNA is not scored by another method: the run stops and names the choices.
    no_rna=md.MuData({'guide':guide.copy(),'protein':protein.copy()});no_rna.write_h5mu(root/'no_rna.h5mu')
    for name,argv in [('no_rna_default',without_method(run,'no_rna_default')),('no_rna_named',run.copy())]:
        argv[argv.index('--input-h5mu')+1]=str(root/'no_rna.h5mu');argv[argv.index('--out-dir')+1]=str(root/name)
        p=subprocess.run(argv,capture_output=True,text=True)
        assert p.returncode!=0 and 'no RNA modality' in p.stderr and '--doublets scrublet' in p.stderr and '--doublets none' in p.stderr,p.stderr
        assert not (root/name/'analysis.h5mu').exists()
    # A capture under 100 cells is not scored: its cells are kept, marked unscored, and the record
    # and the log say so; the other capture is scored and filtered as usual.
    few=a[:60].copy();few.obs_names=['few_'+s for s in few.obs_names]
    mixed_rna=ad.concat([a,few],label='capture',keys=['captureA','small'],index_unique=None)
    mixed=md.MuData({'rna':mixed_rna});mixed.obs=mixed_rna.obs.copy();mixed.write_h5mu(root/'mixed.h5mu')
    cmd=without_method(run,'mixed')+['--doublet-sample-key','obs:capture'];cmd[cmd.index('--input-h5mu')+1]=str(root/'mixed.h5mu')
    p=subprocess.run(cmd,capture_output=True,text=True);assert p.returncode==0,p.stderr
    assert '60 cells in 1 capture(s) with fewer than 100 cells are not scored' in p.stderr,p.stderr
    record=json.loads((root/'mixed/run_record.json').read_text())['results']['doublets']
    assert record['n_unscored_cells']==60 and record['n_unscored_captures']==1 and 'not scored' in record['unscored']
    assert record['per_capture']['small']['skipped'].startswith('fewer than 100 cells') and record['per_capture']['small']['n_cells']==60
    assert record['per_capture']['captureA']['runs']['n_runs']==5 and record['n_removed']==record['n_predicted_doublets']>0
    output=md.read_h5mu(root/'mixed/analysis.h5mu')
    small=output.obs.loc[list(few.obs_names)]
    assert len(small)==60 and (small.doublet_class=='unscored').all() and small.doublet_score.isna().all()
    assert not small.predicted_doublet.astype(bool).any()
    scored=output.obs.loc[~output.obs_names.isin(few.obs_names)]
    assert len(scored)==len(obs)-record['n_removed'] and (scored.doublet_class=='singlet').all()
    # A called cell with no RNA counts does not stop the default. It is not scored: it is kept,
    # with class unscored and a NaN score, and the other cells get the scores and calls of the
    # object without it. The record and the log give the number of such cells.
    def zeroed(source,names):
        z=source.copy();counts=z.layers['counts'].tolil()
        for name in names: counts[z.obs_names.get_loc(name),:]=0
        z.layers['counts']=counts.tocsr();z.X=z.layers['counts'].copy();return z
    def scoring_rows(name):
        lines=(root/name/'tables/cells_doublet_scoring.tsv').read_text().splitlines()
        return {line.split('\t')[0]:line for line in lines[1:]}
    def default_run(name,source,extra=()):
        cmd=without_method(run,name)+list(extra);cmd[cmd.index('--input-h5mu')+1]=str(root/source)
        p=subprocess.run(cmd,capture_output=True,text=True);assert p.returncode==0,p.stderr
        return json.loads((root/name/'run_record.json').read_text())['results']['doublets'],p.stderr
    rna_zero=zeroed(a,['c3']);others=obs.index.drop('c3')
    with_zero=md.MuData({'rna':rna_zero,'guide':guide.copy(),'protein':protein.copy()});with_zero.obs=obs.copy()
    with_zero.write_h5mu(root/'zero.h5mu')
    without=md.MuData({'rna':a[others].copy(),'guide':guide[others].copy(),'protein':protein[others].copy()})
    without.obs=obs.loc[others].copy();without.write_h5mu(root/'without.h5mu')
    zero_rec,zero_log=default_run('zero','zero.h5mu')
    without_rec,_=default_run('without','without.h5mu')
    assert '1 cell(s) with no RNA counts are not scored' in zero_log and 'capture(s)' not in zero_log,zero_log
    zero_rows,without_rows=scoring_rows('zero'),scoring_rows('without')
    assert list(zero_rows)==list(obs.index) and list(without_rows)==list(others)
    assert zero_rows['c3'].endswith('\tnan\tFalse\tunscored')
    assert all(zero_rows[c]==without_rows[c] for c in others)
    assert not any(zero_rows[c].endswith('unscored') for c in others)
    assert zero_rec['n_unscored_zero_count_cells']==1 and zero_rec['n_unscored_cells']==1 and zero_rec['n_unscored_captures']==0
    assert 'no RNA counts' in zero_rec['unscored_zero_count'] and 'unscored' not in zero_rec
    zero_capture,=zero_rec['per_capture'].values()
    assert zero_capture['n_unscored_zero_count_cells']==1 and zero_capture['n_real']==len(obs)-1
    assert zero_capture['n_upstream_called_cells']==len(obs)
    assert without_rec['n_unscored_zero_count_cells']==0 and 'unscored_zero_count' not in without_rec
    assert zero_rec['n_removed']==zero_rec['n_predicted_doublets']==without_rec['n_predicted_doublets']>0
    output=md.read_h5mu(root/'zero/analysis.h5mu')
    assert output.n_obs==len(obs)-zero_rec['n_removed'] and all('c3' in v.obs_names for v in output.mod.values())
    kept=output.obs.loc['c3']
    assert kept.doublet_class=='unscored' and np.isnan(kept.doublet_score) and not bool(kept.predicted_doublet)
    # Cells without counts do not count towards the 100 cells a capture needs: a capture of 130
    # cells, 40 of them without counts, is not scored as a whole, and the other capture gets
    # the scores it has beside any other unscored capture.
    thin=a[:130].copy();thin.obs_names=['thin_'+s for s in thin.obs_names]
    thin=zeroed(thin,list(thin.obs_names[:40]))
    thin_rna=ad.concat([a,thin],label='capture',keys=['captureA','thin'],index_unique=None)
    thin_mu=md.MuData({'rna':thin_rna});thin_mu.obs=thin_rna.obs.copy();thin_mu.write_h5mu(root/'thin.h5mu')
    thin_rec,thin_log=default_run('thin','thin.h5mu',['--doublet-sample-key','obs:capture'])
    assert '130 cells in 1 capture(s) with fewer than 100 cells with RNA counts are not scored' in thin_log,thin_log
    assert '40 cell(s) with no RNA counts are not scored' in thin_log,thin_log
    skipped=thin_rec['per_capture']['thin']
    assert skipped['skipped'].startswith('fewer than 100 cells with RNA counts') and skipped['n_cells']==130
    assert skipped['n_unscored_zero_count_cells']==40 and thin_rec['per_capture']['captureA']['n_unscored_zero_count_cells']==0
    assert thin_rec['n_unscored_cells']==130 and thin_rec['n_unscored_captures']==1 and thin_rec['n_unscored_zero_count_cells']==40
    thin_rows,mixed_rows=scoring_rows('thin'),scoring_rows('mixed')
    assert all(thin_rows[c]==mixed_rows[c] for c in obs.index)
    assert all(thin_rows[c].endswith('\tnan\tFalse\tunscored') for c in thin.obs_names)
    output=md.read_h5mu(root/'thin/analysis.h5mu')
    assert set(thin.obs_names)<=set(output.obs_names) and output.n_obs==thin_rna.n_obs-thin_rec['n_removed']
    # op iterative-xgb does the same on its one capture: the cell's row is nan and False, the
    # other rows are those of the input without it, and the optional files leave it out.
    rna_zero.write_h5ad(root/'zero.h5ad');a[others].copy().write_h5ad(root/'without.h5ad')
    def op_rows(source,name):
        cmd=common.copy();cmd[cmd.index('--input')+1]=str(root/source)
        p=subprocess.run(cmd+['--threads','4','--out',str(root/(name+'.tsv')),'--diagnostics-prefix',str(root/name)],capture_output=True,text=True)
        assert p.returncode==0,p.stderr
        return json.loads(p.stdout),(root/(name+'.tsv')).read_text().splitlines(),p.stderr
    op_rec,op_zero,op_log=op_rows('zero.h5ad','op_zero')
    op_without_rec,op_without,_=op_rows('without.h5ad','op_without')
    assert op_zero.count('c3\tnan\tFalse')==1 and [line for line in op_zero if line!='c3\tnan\tFalse']==op_without
    assert op_rec['n_unscored_zero_count_cells']==1 and op_without_rec['n_unscored_zero_count_cells']==0
    assert '1 cell(s) with no RNA counts are not scored' in op_log,op_log
    for suffix in ('.features.tsv','.simulated.tsv'):
        assert (root/('op_zero'+suffix)).read_bytes()==(root/('op_without'+suffix)).read_bytes()
    few_zero=zeroed(a[:120].copy(),list(obs.index[:30]));few_zero.write_h5ad(root/'few_zero.h5ad')
    cmd=common.copy();cmd[cmd.index('--input')+1]=str(root/'few_zero.h5ad')
    p=subprocess.run(cmd+['--out',str(root/'bad.tsv')],capture_output=True,text=True)
    assert p.returncode!=0 and 'at least 100 cells with counts' in p.stderr,p.stderr
    # Capture identities are separate from Harmony's batch correction. All rows
    # are scored before QC, including the positive-depth cell that fails gene QC.
    a2=a.copy(); a2.obs_names=['second_'+s for s in obs.index]
    joined=ad.concat([a,a2],label='capture',keys=['captureA','captureB'],index_unique=None)
    raw=joined.layers['counts'].tolil();raw[0,:]=0;raw[0,0]=5
    joined.layers['counts']=raw.tocsr();joined.X=joined.layers['counts'].copy()
    guide2=ad.AnnData(sparse.csr_matrix(np.ones((joined.n_obs,2),dtype=np.float32)),obs=joined.obs.copy(),var=guide.var.copy())
    two=md.MuData({'rna':joined,'guide':guide2});two.obs=joined.obs.copy();two.write_h5mu(root/'two.h5mu')
    run2=run.copy();run2[run2.index('--input-h5mu')+1]=str(root/'two.h5mu');run2[run2.index('--out-dir')+1]=str(root/'two')
    run2[run2.index('--cell-filter')+1]='thresholds'
    run2 += ['--min-rna-counts','0','--min-rna-genes','2','--doublet-sample-key','obs:capture']
    p=subprocess.run(run2,capture_output=True,text=True);assert p.returncode==0,p.stderr
    record=json.loads((root/'two/run_record.json').read_text())['results']['doublets']
    assert record['n_scoring_input_cells']==2*len(obs)
    assert set(record['per_capture'])=={'captureA','captureB'}
    assert all(v['n_upstream_called_cells']==len(obs) for v in record['per_capture'].values())
    output=md.read_h5mu(root/'two/analysis.h5mu')
    assert 'c0' not in output.obs_names
    assert all(list(v.obs_names)==list(output.obs_names) for v in output.mod.values())
    # Changing other captures cannot affect this one: compare against a run of
    # captureB alone with the same capture name/derived seed.
    isolated=md.MuData({'rna':a2});isolated.obs=a2.obs.copy();isolated.obs['capture']='captureB'
    isolated.write_h5mu(root/'isolated.h5mu')
    run3=run2.copy();run3[run3.index('--input-h5mu')+1]=str(root/'isolated.h5mu');run3[run3.index('--out-dir')+1]=str(root/'isolated')
    p=subprocess.run(run3,capture_output=True,text=True);assert p.returncode==0,p.stderr
    both=pd.read_csv(root/'two/tables/cells_doublet_scoring.tsv',sep='\t').set_index('barcode')
    solo=pd.read_csv(root/'isolated/tables/cells_doublet_scoring.tsv',sep='\t').set_index('barcode')
    assert np.array_equal(both.loc[solo.index,'doublet_score'],solo.doublet_score)
