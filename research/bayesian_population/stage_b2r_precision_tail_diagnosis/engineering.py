"""Matched microprofiling and immutable B2 failing-case readback."""
import json,math,time,io,subprocess
from pathlib import Path
import numpy as np
from scipy.special import ndtri
from .common import OUT,OLD,ROOT,SOURCE,write,read,sha,git,accounting,preservation,install
from .emissions import emit,conditional_rb,population,full_targets
from ..engines import generator
from ..stage_b2_posterior_tail_diagnosis.posterior import Sampler
from ..stage_b2_posterior_tail_diagnosis.study import identity_seed
from ..stage_b2_posterior_tail_diagnosis.functionals import evaluate
NUMERICAL=dict(family_risk=.001,output_ceiling=40000000,checkpoints=[64,128],moment_absolute=1e-7)
def fixture(domain,n,remote=False):
 z=(.65 if n<50 else 1.)*ndtri((np.arange(n)+.5)/n)
 if remote:z[-1]=(4. if domain=='real' else 2.) if n<50 else (6. if domain=='real' else 2.5)
 return z if domain=='real' else np.exp(z)
def coordinates(domain):return (2.,[[-1.6,1.6]]) if domain=='real' else (math.exp(1),[[math.exp(-1.6),math.exp(1.6)]])
def readback():
 from ..stage_b2_posterior_tail_diagnosis.delivery import verify
 assert verify(ROOT)['status']=='PASS'
 for name in ['posterior.py','functionals.py']:
  p=ROOT/'research/bayesian_population/stage_b2_posterior_tail_diagnosis'/name
  blob=subprocess.check_output(['git','show','f9560ca553dc09341e386d1a0a7f0f5c6dc390b3:'+str(p.relative_to(ROOT))],cwd=ROOT)
  assert blob==p.read_bytes()
 d=OLD/'fits/R1-E-positive-0';identity=read(d/'identity.json');arrays=[];records=[]
 for c in range(4):
  values=[]
  for p in sorted((d/('chain-'+str(c))).glob('chunk-*.json'),key=lambda q:int(q.stem.split('-')[-1])):
   meta=read(p);assert sha(p.with_suffix('.npz'))==meta['npz_sha256']
   with np.load(p.with_suffix('.npz')) as z:
    values.extend(z['values']);labels=z['labels'];block=z['values']
   if not records or not any(r['chain']==c for r in records):
    sampler=Sampler(fixture('positive',8),'positive',1,c);sampler.labels=labels[0].astype(int);sampler.g=float(block[0,10]);sampler.iteration=meta['state']['iteration']-len(block)+1
    old_seed=2026122097+identity_seed('R1-E-positive-0'+'output')+c
    replay=evaluate(sampler,old_seed,math.exp(1),[math.exp(-1.6),math.exp(1.6)])[0]
    assert np.array_equal(replay,block[0]);records.append(dict(chain=c,first_output_bitwise='PASS',first_chunk_sha256=sha(p.with_suffix('.npz'))))
  arrays.append(values)
 a=np.asarray(arrays);x=a[:,:,5];rb=a[:,:,15];mean=float(x.mean());centered=(x-mean)**2;flat=np.sort(centered.ravel())[::-1]
 original=read(d/'result.json');diag={r['target']:r for r in original['qualification']['targets']}
 se=diag['tail_M2']['mcse_mean'];rbse=diag['RB_tail_M2']['mcse_mean'];B=max(0,se*se-rbse*rbse)*x.size;A=rbse*rbse*x.size
 blocks=[]
 for k in [4,8,16]:
  z=x[:,:x.shape[1]//k*k].reshape(4,k,-1).mean(axis=2);r=rb[:,:rb.shape[1]//k*k].reshape(4,k,-1).mean(axis=2)
  blocks.append(dict(blocks_per_chain=k,raw_chain_block_means=z.tolist(),RB_chain_block_means=r.tolist(),raw_between_block_mean_variance=float(z.var(ddof=1)),RB_between_block_mean_variance=float(r.var(ddof=1))))
 out=dict(status='PASS',source_run=identity['source_commit'],original_result_sha256=sha(d/'result.json'),stored_shape=list(a.shape),replays=records,raw_mean=mean,RB_mean=float(rb.mean()),raw_MCSE=se,RB_MCSE=rbse,raw_max=float(x.max()),raw_p999=float(np.quantile(x,.999)),largest_1pct_squared_deviation_fraction=float(flat[:max(1,len(flat)//100)].sum()/flat.sum()),A_variance_guide=A,B_variance_guide=B,projection={str(m):math.sqrt(rbse**2+(se**2-rbse**2)/m) for m in [1,2,4]},blocks=blocks,scope='Historical read-only engineering; B2 gate remains UNRESOLVED. A/B is an illustrative approximation using original RB and full MCSE, not an exact causal variance decomposition.')
 write('B2_READBACK.json',out);return out
def profile():
 rows=[]
 for domain in ['real','positive']:
  for n in [8,50,100]:
   for remote in [False,True]:
    sampler=Sampler(fixture(domain,n,remote),domain,202612204713,2 if remote else 0);threshold,actions=coordinates(domain)
    for _ in range(8):sampler.step()
    states=[];start=time.process_time()
    for _ in range(20):sampler.step();states.append(sampler.state())
    sweep=(time.process_time()-start)/20
    schedules=[]
    for m in [0,1,2,4]:
     start=time.process_time();buf=[]
     for state in states:
      sampler.restore(state)
      if m:buf.append(emit(sampler,8801903,threshold,actions,m,NUMERICAL,True)['raw'].mean(axis=0).tolist())
      else:
       nn,t,v=sampler.atoms(generator(8801903,sampler.iteration,801));conditional_rb(sampler,nn,t,v,threshold,actions)
     schedules.append(dict(inner=m,CPU_per_output=(time.process_time()-start)/len(states)))
    rows.append(dict(domain=domain,n=n,remote=remote,states=len(states),sweep_CPU=sweep,schedules=schedules))
 out=dict(status='PASS',source_commit=git('rev-parse','HEAD'),numerical=NUMERICAL,rows=rows,scope='Matched states and distinct emission streams; these four timing fixture families are not independent qualification. Includes all partial moments/score; no new prior bank.')
 write('PROFILE.json',out);return out
if __name__=='__main__':
 with accounting('B2R-engineering-readback-and-matched-profile'):
  preservation();readback();p=profile();print(json.dumps(p),flush=True)
