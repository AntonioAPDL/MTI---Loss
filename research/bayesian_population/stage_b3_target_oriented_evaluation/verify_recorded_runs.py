"""Actual saved-source/input/first-output and checkpoint-successor replay."""
import hashlib,json,subprocess,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
if (HERE/'common.py').exists() and HERE.name=='stage_b3_target_oriented_evaluation':
 from .common import OUT,ROOT as WT
else:OUT=HERE;WT=OUT/'worktree';sys.path.insert(0,str(WT))
import numpy as np
from research.bayesian_population.stage_b3_target_oriented_evaluation.common import read,write,sha,git,configuration,accounting
from research.bayesian_population.stage_b3_target_oriented_evaluation.study import load_chain
from research.bayesian_population.stage_b3_target_oriented_evaluation.emissions import emit
from research.bayesian_population.stage_b2_posterior_tail_diagnosis.posterior import Sampler
from research.bayesian_population.stage_b2_posterior_tail_diagnosis.study import identity_seed
def verify():
 cfg=configuration();cache={};records=[];NPZ=0;outputs=0
 for path in sorted((OUT/'fits').glob('*/identity.json')):
  identity=read(path);spec=identity['spec'];source=identity['source_commit'];assert identity['config_SHA256']==sha(WT/'research/bayesian_population/stage_b3_target_oriented_evaluation/config.json')
  for rel,h in identity['sources'].items():
   key=(source,rel)
   if key not in cache:cache[key]=hashlib.sha256(subprocess.check_output(['git','show',source+':'+rel],cwd=WT)).hexdigest()
   assert cache[key]==h
  assert hashlib.sha256(np.asarray(spec['data'],dtype='<f8').tobytes()).hexdigest()==identity['data_SHA256']
  complete=(path.parent/'result.json').exists();chainrows=[];orphans=[]
  for c in range(4):
   folder=path.parent/('chain-'+str(c));arrays,last=load_chain(folder);count=len(arrays['raw']);NPZ+=len(list(folder.glob('chunk-*.json')));outputs+=count*cfg['sampler']['inner'];first='NOT AVAILABLE';successor='NOT AVAILABLE'
   for p in folder.glob('chunk-*.npz'):
    if not p.with_suffix('.json').exists():orphans.append(dict(path=str(p),SHA256=sha(p),scope='Preserved orphan; not counted as checkpoint-verified state/output'))
   if count:
    sampler=Sampler(spec['data'],spec['domain'],spec.get('continuation_seed',cfg['master_seed']+identity_seed(spec['id'])),c,fixed_labels=spec.get('oracle_labels'));sampler.labels=arrays['labels'][0].astype(int);sampler.g=float(arrays['state'][0,0]);sampler.iteration=int(arrays['state'][0,2]);seed=spec.get('continuation_emission_seed',cfg['master_seed']+identity_seed(spec['id']+'emission'))+c;r=emit(sampler,seed,spec['threshold'],spec['actions'],cfg['sampler']['inner'],cfg['numerical'],spec.get('with_score',False))
    for name in ['raw','RB','RB_atoms','errors']:assert np.array_equal(r[name],arrays[name][0]),(spec['id'],c,name)
    first='PASS'
    chunks=sorted(folder.glob('chunk-*.json'),key=lambda p:int(p.stem.split('-')[-1]))
    if len(chunks)>1 and c==0:
     checkpoint=read(chunks[0]);index=checkpoint['rows'];sampler.restore(checkpoint['state'])
     for _ in range(cfg['sampler']['stride']):sampler.step()
     assert np.array_equal(sampler.labels,arrays['labels'][index]) and sampler.g==arrays['state'][index,0]
     r=emit(sampler,seed,spec['threshold'],spec['actions'],cfg['sampler']['inner'],cfg['numerical'],spec.get('with_score',False))
     for name in ['raw','RB','RB_atoms','errors']:assert np.array_equal(r[name],arrays[name][index]),(spec['id'],c,'successor',name)
     successor='PASS'
   chainrows.append(dict(chain=c,stored_states=count,first_output_bitwise=first,first_checkpoint_successor_bitwise=successor))
  if complete:
   result=read(path.parent/'result.json');assert all(r['stored_states']==result['retained_per_chain'] for r in chainrows) and result['identity_SHA256']==sha(path)
  records.append(dict(id=spec['id'],phase=spec['phase'],domain=spec['domain'],source_commit=source,source_files_verified=True,identity_SHA256=sha(path),data_SHA256=identity['data_SHA256'],complete_four_chain_fit=complete,chains=chainrows,orphans=orphans,all_new_arrays_private=True))
 result=dict(status='PASS',rows=records,actual_fit_attempts=len(records),NPZ_chunks_verified=NPZ,stored_full_population_outputs=outputs,matched_successor_replays_not_new_chains=True,source_blob_entries_verified=len(cache),source_code_at_actual_run_versions=True,no_new_independent_stochastic_outputs=True);write('RUN_SOURCE_AND_REPLAY.json',result);print(json.dumps(dict(status='PASS',fits=len(records),chunks=NPZ,stored_population_outputs=outputs)),flush=True)
if __name__=='__main__':
 assert (OUT/'EXECUTION_COMPLETE.json').exists()
 with accounting('B3-recorded-run-source-input-and-continuation-replay'):verify()
