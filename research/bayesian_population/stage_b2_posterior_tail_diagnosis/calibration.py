"""Independent CRP truth construction, interval ranks and defect sensitivity."""
import math
import numpy as np
from scipy.stats import kstest
from .common import CONFIG
from ..engines import generator
from ..dpm_target_qualification.model import design_a

def prior_atom(rng,p,g):
 for _ in range(100000):
  precision=rng.gamma(p.variance_shape)
  if precision>=p.variance_scale/p.variance_max:
   v=p.variance_scale/precision;return float(g+math.sqrt(v/p.mean_precision)*rng.normal()),float(v)
 raise ArithmeticError('independent prior Gamma rejection cap')

def own_model(domain,replicate,n=None):
 p=design_a(domain);n=CONFIG['SBC']['n'] if n is None else n
 rng=generator(CONFIG['seeds']['master'],330,0 if domain=='real' else 1,replicate)
 g=float(p.center+p.global_sd*rng.normal());counts=[];theta=[];v=[];z=[];labels=[]
 for i in range(n):
  probabilities=np.r_[counts,p.alpha]/(i+p.alpha);j=int(rng.choice(len(probabilities),p=probabilities))
  if j==len(counts):
   t,vv=prior_atom(rng,p,g);counts.append(0);theta.append(t);v.append(vv)
  counts[j]+=1;labels.append(j);z.append(float(rng.normal(theta[j],math.sqrt(v[j]))))
 # Truth G conditional on latent parameters, using independent Gamma-rejection
 # atoms rather than posterior sampler/transitions. Exact joint CRP construction;
 # finite storage approximation is explicit, with residual carried separately.
 top=rng.dirichlet(np.r_[counts,p.alpha]);weights=list(top[:-1]);remainder=float(top[-1]);T=list(theta);V=list(v)
 for _ in range(128):
  t,vv=prior_atom(rng,p,g);stick=rng.beta(1,p.alpha);weights.append(remainder*stick);T.append(t);V.append(vv);remainder*=1-stick
 y=np.array(z) if domain=='real' else np.exp(z)
 return y,dict(g=g,weights=weights,theta=T,variance=V,residual=remainder,labels=labels,occupied_theta=theta,occupied_variance=v,counts=counts,generator='independent CRP + conditional occupied Dirichlet/residual DP, K128',new_independent_pair=True)

def interval_rank(truth,posterior,rng):
 a,b=map(float,truth);p=np.asarray(posterior,float)
 if a>b or p.ndim!=2 or p.shape[1]!=2 or np.any(p[:,0]>p[:,1]):raise ValueError('ordered rank enclosures')
 low=int(np.sum(p[:,1]<a));high=int(np.sum(p[:,0]<=b))
 if a==b and np.all(p[:,0]==p[:,1]):
  less=int(np.sum(p[:,0]<a));ties=int(np.sum(p[:,0]==a));rank=less+int(rng.integers(ties+1));return [rank,rank]
 return [low,high]

def synthetic_power():
 rng=generator(CONFIG['seeds']['master'],770,9001);n=CONFIG['SBC']['replicates_per_domain'];B=CONFIG['SBC']['power_replicates'];alpha=.05/(2*len(CONFIG['SBC']['targets']))
 rows=[]
 for name,a,b in [('Beta(.15,.15)',.15,.15),('Beta(15,15)',15,15),('Beta(1,12)',1,12),('Beta(12,1)',12,1)]:
  samples=rng.beta(a,b,size=(B,n));rejected=int(sum(kstest(s,'uniform').pvalue<alpha for s in samples))
  rows.append(dict(alternative=name,N_outer=n,experiments=B,rejected=rejected,power=rejected/B,MCSE=math.sqrt((rejected/B)*(1-rejected/B)/B),passed=bool(rejected/B>=CONFIG['SBC']['power_min'])))
 uniform=rng.random((B,n));false=int(sum(kstest(s,'uniform').pvalue<alpha for s in uniform))
 return dict(rows=rows,all_detected=all(r['passed'] for r in rows),null_false_rejection=false/B,per_target_alpha=alpha,scope='Sensitivity to prespecified gross rank defects only; no own-model SBC yet')

def require_phase(gates,phase):
 required=['G0','G1','G2'] if phase=='SBC' else ['G0','G1','G2','G3']
 if any(gates.get(key)!='PASS' for key in required):raise RuntimeError('phase prerequisites not passed: '+phase)
