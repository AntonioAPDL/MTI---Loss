"""Shared-global infinite-stick prior prefixes with replayable independent streams."""
import hashlib,json,math
from pathlib import Path
import numpy as np
from scipy.special import logsumexp,log_ndtr
from .common import CONFIG,seed_words,safe_path,write,sha,require_allocation
from .prior import specification,variance_inverse,predictive,absolute_component_first
from ..distributions import MixtureDraw
from ..dpm_target_qualification.moments import raw_interval

class Prefix:
 def __init__(self,domain,prior,bank,replicate,fixture=False):
  if not fixture:require_allocation()
  if not isinstance(replicate,int) or replicate<0:raise ValueError('nonnegative integer replicate')
  self.domain,self.name,self.bank,self.replicate=domain,prior,bank,replicate
  self.p=specification(prior,domain)
  self.streams={key:np.random.Generator(np.random.PCG64(np.random.SeedSequence(seed_words(domain,prior,bank,replicate,key)))) for key in ['global','stick','variance','location']}
  self.g=float(self.p.center+self.p.global_sd*self.streams['global'].normal())
  self.w=[];self.theta=[];self.v=[];self.log_residual=0.

 def extend(self,K):
  if not isinstance(K,int) or K<len(self.w) or K>1024:raise ValueError('append-only integer prefix up to hard cap 1024')
  for j in range(len(self.w),K):
   u=float(self.streams['stick'].random())
   q=float(self.streams['variance'].random())
   if not 0<u<1 or not 0<q<1:raise ArithmeticError('unrepresentable open-uniform draw; no clipping')
   log_remaining=math.log(u)/self.p.alpha
   logw=self.log_residual+math.log(-math.expm1(log_remaining))
   if logw<math.log(np.nextafter(0.,1.)):raise ArithmeticError('stick weight underflow; retain failed population')
   v=variance_inverse(q,self.p.variance_shape,self.p.variance_scale,self.p)
   theta=self.g+math.sqrt(v/self.p.mean_precision)*float(self.streams['location'].normal())
   self.w.append(math.exp(logw));self.v.append(v);self.theta.append(theta)
   self.log_residual+=log_remaining
  if abs(math.fsum(self.w)+self.residual-1)>1e-12:raise ArithmeticError('prefix plus visible residual mass inconsistent')
  return self

 @property
 def residual(self):
  if self.log_residual<math.log(np.nextafter(0.,1.)):raise ArithmeticError('residual underflow; use explicit unresolved status')
  return math.exp(self.log_residual)

 def mixture(self):
  if not self.w:raise ValueError('empty prefix')
  return MixtureDraw(np.asarray(self.w)/math.fsum(self.w),self.theta,self.v,self.domain)

 def checkpoint(self,path):
  path=safe_path(path);path.parent.mkdir(parents=True,exist_ok=True)
  arrays=path.with_suffix('.npz')
  with arrays.open('xb') as f:np.savez_compressed(f,w=self.w,theta=self.theta,v=self.v)
  rec=dict(domain=self.domain,prior=self.name,bank=self.bank,replicate=self.replicate,g=self.g,
   log_residual=self.log_residual,K=len(self.w),streams={k:r.bit_generator.state for k,r in self.streams.items()},
   arrays=str(arrays),array_sha256=sha(arrays),version=CONFIG['version'])
  write(path.with_suffix('.json'),rec);return path.with_suffix('.json')

 @classmethod
 def restore(cls,path,fixture=False):
  if not fixture:require_allocation()
  path=safe_path(path);r=json.loads(path.read_text());arrays=safe_path(r['arrays'])
  if sha(arrays)!=r['array_sha256'] or r['version']!=CONFIG['version']:raise ValueError('corrupt checkpoint/version')
  self=cls(r['domain'],r['prior'],r['bank'],r['replicate'],fixture=fixture)
  with np.load(arrays,allow_pickle=False) as z:
   self.w=z['w'].tolist();self.theta=z['theta'].tolist();self.v=z['v'].tolist()
  if len(self.w)!=r['K'] or len(self.theta)!=r['K'] or len(self.v)!=r['K']:raise ValueError('checkpoint length mismatch')
  if not math.isfinite(r['g']) or not math.isfinite(r['log_residual']) or r['log_residual']>=0:raise ValueError('invalid checkpoint globals')
  self.g=r['g'];self.log_residual=r['log_residual']
  for key,state in r['streams'].items():self.streams[key].bit_generator.state=state
  self.mixture() # validates arrays and positive variance
  return self

def prefix_raw(prefix):
 d=prefix.mixture();w=d.weights;m=d.loc;v=d.variance
 if prefix.domain=='positive':
  raw={str(k):float(math.exp(logsumexp(np.log(w)+k*m+.5*k*k*v))) for k in [1,2,4]}
  absolute_first=raw['1']
 else:
  raw={'1':d.mu,'2':float(np.dot(w,m*m+v)),'4':float(np.dot(w,m**4+6*m*m*v+3*v*v))}
  absolute_first=float(np.dot(w,absolute_component_first(m,v)))
 within=float(np.dot(w,v)) if prefix.domain=='real' else float(np.dot(w,np.exp(2*m+v)*np.expm1(v)))
 return dict(raw=raw,mean=d.mu,sd=d.sigma,variance=d.sigma**2,
  within_variance=within,between_variance=d.sigma**2-within,absolute_first=absolute_first,
  CV=d.sigma/d.mu if prefix.domain=='positive' and d.mu>0 else None,
  largest_component_weight=float(w.max()),latent_partition_mass_theta_above_g=float(np.dot(prefix.w,np.array(prefix.theta)>prefix.g)))

def residual_bounds(prefix,checkpoint_index):
 if checkpoint_index not in range(6):raise ValueError('registered checkpoint index')
 raw=prefix_raw(prefix);delta=CONFIG['residual_risk_per_population']*2**(-checkpoint_index-1)/(1-2**-6)/3
 conditional={1:math.sqrt(predictive(prefix.p,'real',2,prefix.g)) if prefix.domain=='real' else predictive(prefix.p,'positive',1,prefix.g),
  2:predictive(prefix.p,prefix.domain,2,prefix.g),4:predictive(prefix.p,prefix.domain,4,prefix.g)}
 bounds={str(k):prefix.residual*conditional[k]/delta for k in [1,2,4]}
 targets={'1':CONFIG['residual_first_relative']*max(1,raw['absolute_first']),
  '2':CONFIG['residual_second_relative']*max(1,raw['raw']['2']),
  '4':CONFIG['residual_fourth_relative']*max(1,raw['raw']['4'])}
 keep=1-prefix.residual;mean=raw['mean']
 mu=[keep*mean-bounds['1'],keep*mean+bounds['1']]
 if prefix.domain=='positive':mu[0]=keep*mean
 second=[keep*raw['raw']['2'],keep*raw['raw']['2']+bounds['2']]
 sq=[0 if mu[0]<=0<=mu[1] else min(x*x for x in mu),max(x*x for x in mu)]
 variance=[max(0,second[0]-sq[1]),max(0,second[1]-sq[0])]
 return dict(status='CONDITIONAL_ANALYTIC_BOUND_FLOAT_INPUTS',checkpoint_index=checkpoint_index,
  delta_per_moment_this_checkpoint=delta,delta_total_per_population=CONFIG['residual_risk_per_population'],
  omitted_abs_moments_upper=bounds,residual_mass=prefix.residual,log_residual=prefix.log_residual,
  conditional_base_moments={str(k):v for k,v in conditional.items()},mean_interval=mu,second_interval=second,
  variance_interval=variance,sd_interval=[math.sqrt(x) for x in variance],
  fourth_interval=[keep*raw['raw']['4'],keep*raw['raw']['4']+bounds['4']],
  tolerances_met=bool(prefix.residual<=CONFIG['residual_mass_tolerance'] and all(bounds[k]<=targets[k] for k in targets) and variance[0]>0),
  target_tolerances=targets,w2_squared_upper=2*prefix.residual*raw['raw']['2']+2*bounds['2'],
  caveat='Probabilistic omitted-moment Markov bounds conditional on valid analytic inputs; floating integration/kernel errors are not outward certified. Not simultaneous over populations.')

def quantile_sandwich(mixture,residual,p):
 if not 0<=residual<1 or not 0<=p<=1:raise ValueError('valid residual/probability')
 if p==0:
  q=mixture.offset if mixture.domain=='positive' else -math.inf;return q,q
 if p==1:return math.inf,math.inf
 low=mixture.offset if mixture.domain=='positive' else -math.inf
 high=math.inf
 if p>residual:low=float(mixture.quantile((p-residual)/(1-residual)))
 if p<1-residual:high=float(mixture.quantile(p/(1-residual)))
 return low,high

def tail_queries(prefix):
 d=prefix.mixture();raw=prefix_raw(prefix);rows=[]
 tails=[(f'left_{t}',-math.inf,-t) for t in [2,4,8]]+[(f'right_{t}',t,math.inf) for t in [2,4,8]] if prefix.domain=='real' else [('left_exp-2',0,math.exp(-2))]+[(f'right_exp{t}',math.exp(t),math.inf) for t in [2,4,6]]
 for name,lo,hi in tails:
  per=np.array([[raw_interval(lo,hi,float(m),float(v),k,prefix.domain) for m,v in zip(d.loc,d.variance)] for k in [0,1,2]])
  vals=per@d.weights;absolute_first=-vals[1] if hi<=0 else vals[1]
  cutoff=hi if math.isfinite(hi) else lo
  coordinate=cutoff if prefix.domain=='real' else math.log(cutoff)
  normal_coordinate=(coordinate-d.loc)/d.sd if math.isfinite(hi) else (d.loc-coordinate)/d.sd
  logprob=float(logsumexp(np.log(d.weights)+log_ndtr(normal_coordinate)))
  central=float(vals[2]-2*d.mu*vals[1]+d.mu*d.mu*vals[0])
  if central < -1e-10*max(1,vals[2]):raise ArithmeticError('negative centered tail contribution')
  rows.append(dict(name=name,probability=float(vals[0]),log_probability=logprob,probability_underflow=bool(vals[0]==0 and math.isfinite(logprob)),signed_first=float(vals[1]),absolute_first=float(absolute_first),raw_second=float(vals[2]),centered_variance_contribution=max(0,central),centered_roundoff_adjustment=max(0,-central),
   absolute_first_share=float(absolute_first/raw['absolute_first']),raw_second_share=float(vals[2]/raw['raw']['2']),centered_variance_share=max(0,central)/raw['variance'],
   largest_component_tail_second_share=float(np.max(d.weights*per[2])/vals[2]) if vals[2]>0 else None,
   no_rare_sample={str(n):float(math.exp(n*math.log1p(-float(vals[0])))) if vals[0]<1 else 0. for n in [100,500]},
   scope='Normalized-prefix approximation; residual first/second/probability uncertainty retained separately. Signed tail first differs from absolute first.'))
 return rows
