"""Source/input replay and descriptive ingredient diagnostics; no new draws."""
import hashlib,json,subprocess,csv
import numpy as np
from .common import OUT,SOURCE,ROOT,CONFIG,sha,write,git
from .fixtures import fixture,coordinates
from .posterior import Sampler
from .functionals import evaluate
from .study import identity_seed,assess
from .reporting import values

def main():
 inventory=[];unique={};aux=[]
 for p in sorted((OUT/'fits').glob('*/identity.json')):
  receipt=json.loads(p.read_text());spec=receipt['spec'];identity=spec['id']
  for name,h in receipt['sources'].items():
   raw=subprocess.check_output(['git','show',receipt['source_commit']+':research/bayesian_population/stage_b2_posterior_tail_diagnosis/'+name],cwd=ROOT)
   assert hashlib.sha256(raw).hexdigest()==h,(identity,name)
  for name in ['posterior.py','functionals.py','fixtures.py']:assert sha(SOURCE/name)==receipt['sources'][name]
  y=fixture(spec);h=hashlib.sha256(np.asarray(y,dtype='<f8').tobytes()).hexdigest();unique.setdefault(h,y.tolist())
  chunk=sorted((p.parent/'chain-0').glob('chunk-*.npz'),key=lambda p:int(p.stem.split('-')[-1]))[0]
  with np.load(chunk) as z:a=z['values'][0];labels=z['labels'][0]
  sampler=Sampler(y,spec['domain'],7,0);sampler.labels=labels.astype(int);sampler.g=float(a[10]);sampler.iteration=CONFIG['sampler']['warmup']+1
  seed=CONFIG['seeds']['master']+identity_seed(identity+'output');threshold,action=coordinates(spec['domain']);np.testing.assert_array_equal(evaluate(sampler,seed,threshold,action)[0],a)
  counts=[]
  for directory in sorted(p.parent.glob('chain-*')):
   total=0
   for r in directory.glob('chunk-*.json'):
    j=json.loads(r.read_text());assert sha(r.with_suffix('.npz'))==j['npz_sha256'];total+=j['rows']
   counts.append(total)
  inventory.append(dict(id=identity,domain=spec['domain'],n=len(y),data_SHA256_little_endian_float64=h,input_provenance='Deterministically reconstructed after fitting from recorded formula/environment and verified by bitwise first-output replay; not claimed prehashed',source_commit=receipt['source_commit'],source_files_verified=True,first_output_bitwise_replay='PASS',stored_pairs_by_chain=counts,checkpointed_pairs=sum(counts),role='original interrupted engineering' if not identity.startswith('R1-') else 'corrected qualification'))
  if identity.startswith('R1-'):
   a=np.array(values(identity));A=a[:,:,6]*(a[:,:,0]+a[:,:,7]*a[:,:,2]);diagnostics=assess(A[:,:,None],['retained_first_moment'],OUT/'auxiliary-diagnostics'/identity)
   case=json.loads((p.parent/'result.json').read_text());attempt=1 if case['extension_used'] else 0
   with (p.parent/('diagnostics-'+str(attempt))/'diagnostics.csv').open() as f:tail=next(row for row in csv.DictReader(f) if row['variable']=='tail_M1')
   aux.append(dict(id=identity,retained_first_moment=dict(mean=float(A.mean()),diagnostic=diagnostics['variables'][0]),tail_first_moment=dict(mean=float(a[:,:,4].mean()),diagnostic=tail),precision_status='UNRESOLVED/descriptive: no separate prospective MCSE margin registered; no qualification promotion'))
 write('INPUTS_AND_RUN_CODE.json',dict(status='PASS',rows=inventory,unique_data_arrays=unique,source_commit=git('rev-parse','HEAD'),no_new_stochastic_draws=True,all_replays_use_same_saved_state_and_output_seed=True))
 write('AUXILIARY_TARGETS.json',dict(status='DESCRIPTIVE ONLY',rows=aux,source_commit=git('rev-parse','HEAD'),scope='No post-outcome precision threshold invented; operational cohort screens and closed G2 unchanged'))
 print(json.dumps(dict(status='PASS',fits_replayed=len(inventory),unique_fixture_arrays=len(unique),checkpointed_state_output_pairs=sum(r['checkpointed_pairs'] for r in inventory))),flush=True)
