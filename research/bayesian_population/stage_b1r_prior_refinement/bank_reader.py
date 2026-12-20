"""Verified old inputs; only saved IDs and frozen same-stream continuations."""
import json,math
from dataclasses import dataclass
from pathlib import Path
import numpy as np
from .common import OUT,OLD,CONFIG,write,sha,require_budget
from ..distributions import MixtureDraw
from ..stage_b1_prior_qualification.population import Prefix
from ..stage_b1_prior_qualification.prior import specification

@dataclass
class Population:
 ident:tuple
 g:float
 w:np.ndarray
 theta:np.ndarray
 v:np.ndarray
 residual:float
 K:int
 original_K:int
 source_checkpoint:str
 def centered(self):
  return MixtureDraw(self.w/math.fsum(self.w),self.theta-self.g,self.v,self.ident[0])

class Reader:
 def __init__(self):
  self.receipt=json.loads((OLD/'ANALYSIS.json').read_text())
  path=Path(self.receipt['path'])/'replicate-manifest.json'
  if sha(path)!=self.receipt['manifest_sha256']:raise ValueError('corrupt old manifest')
  self.rows=json.loads(path.read_text())['records']
  self.index={tuple(r['id']):r for r in self.rows}
  if len(self.rows)!=6144 or len(self.index)!=6144:raise ValueError('missing/duplicate population ID')
 def original(self,ident):
  ident=tuple(ident)
  if ident not in self.index:raise ValueError('not a saved registered ID')
  r=self.index[ident];rp=Path(r['record_path']);cp=Path(r['prefix_checkpoint'])
  if sha(rp)!=r['record_sha256'] or sha(cp)!=r['prefix_checkpoint_sha256']:raise ValueError('corrupt old record/checkpoint')
  c=json.loads(cp.read_text());arr=Path(c['arrays'])
  if OLD not in arr.parents or sha(arr)!=c['array_sha256']:raise ValueError('corrupt or escaped old arrays')
  with np.load(arr,allow_pickle=False) as z:w,t,v=[z[k].copy() for k in ['w','theta','v']]
  return c,w,t,v
 def load(self,ident,K=32):
  c,w,t,v=self.original(ident)
  if K>c['K']:raise ValueError('explicit registered continuation required')
  if K<1:raise ValueError('nonempty prefix')
  residual=math.fsum(w[K:])+math.exp(c['log_residual'])
  if abs(math.fsum(w[:K])+residual-1)>1e-12:raise ValueError('invalid retained mass')
  return Population(tuple(ident),c['g'],w[:K],t[:K],v[:K],residual,K,c['K'],str(self.index[tuple(ident)]['prefix_checkpoint']))
 def continuation(self,ident,K):
  require_budget()
  if list(ident) not in CONFIG['extensions_allowed_IDs'] or K not in CONFIG['extension_checkpoints']:raise ValueError('unregistered extension')
  c,w,t,v=self.original(ident)
  replay=Prefix(*ident,fixture=True).extend(c['K'])
  if not (np.array_equal(replay.w,w) and np.array_equal(replay.theta,t) and np.array_equal(replay.v,v) and replay.g==c['g'] and replay.log_residual==c['log_residual']):raise ValueError('frozen original prefix fails bitwise replay')
  if {k:r.bit_generator.state for k,r in replay.streams.items()}!=c['streams']:raise ValueError('RNG state mismatch')
  if K<c['K']:return self.load(ident,K)
  replay.extend(K)
  folder=OUT/'extensions'/('/'.join(map(str,ident)));folder.mkdir(parents=True,exist_ok=True)
  arrays=folder/f'K{K:04d}.npz';receipt=arrays.with_suffix('.json')
  if receipt.exists():
   rr=json.loads(receipt.read_text())
   if sha(arrays)!=rr['array_sha256']:raise ValueError('corrupt continued prefix')
   with np.load(arrays,allow_pickle=False) as old:
    for key,new in [('w',replay.w),('theta',replay.theta),('v',replay.v)]:
     if not np.array_equal(old[key],new):raise ValueError('nonreproducible continuation')
  else:
   with arrays.open('xb') as f:np.savez_compressed(f,w=replay.w,theta=replay.theta,v=replay.v)
   write(receipt,dict(id=ident,K=K,original_K=c['K'],original_prefix_bitwise='PASS',array_sha256=sha(arrays),original_checkpoint_sha256=self.index[tuple(ident)]['prefix_checkpoint_sha256'],g=c['g'],residual=replay.residual,streams={k:r.bit_generator.state for k,r in replay.streams.items()},N_new_independent_populations=0))
  return Population(tuple(ident),replay.g,np.asarray(replay.w),np.asarray(replay.theta),np.asarray(replay.v),replay.residual,K,c['K'],str(receipt))
