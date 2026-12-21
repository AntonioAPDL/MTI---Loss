"""Independent CRP truth, genuine-draw rank intervals and finite rank testing."""
import math
import numpy as np
from scipy.stats import kstest
from .common import configuration
from .emissions import FULL,population,full_targets,enclosures
from ..engines import generator
from ..dpm_target_qualification.model import design_a
from ..stage_b2_posterior_tail_diagnosis.calibration import prior_atom,interval_rank
from ..stage_b2_posterior_tail_diagnosis.functionals import base_quadrature

def own_model(domain,replicate,cfg=None):
 cfg=configuration() if cfg is None else cfg;p=design_a(domain);n=cfg['SBC']['n'];rng=generator(cfg['master_seed'],930,0 if domain=='real' else 1,replicate)
 g=float(p.global_sd*rng.normal());counts=[];theta=[];variance=[];z=[];labels=[]
 for i in range(n):
  j=int(rng.choice(len(counts)+1,p=np.r_[counts,p.alpha]/(i+p.alpha)))
  if j==len(counts):t,v=prior_atom(rng,p,g);theta.append(t);variance.append(v);counts.append(0)
  counts[j]+=1;labels.append(j);z.append(float(rng.normal(theta[j],math.sqrt(variance[j]))))
 top=rng.dirichlet(np.r_[counts,p.alpha]);w=list(top[:-1]);T=list(theta);V=list(variance);r=float(top[-1])
 for _ in range(128):
  t,v=prior_atom(rng,p,g);stick=rng.beta(1,p.alpha);w.append(r*stick);T.append(t);V.append(v);r*=1-stick
 bv,bw=base_quadrature(p);e2=float(bw@(g*g+(1+1/p.mean_precision)*bv)) if domain=='real' else math.exp(2*g)*float(bw@np.exp(2*(1+1/p.mean_precision)*bv));e1=math.sqrt(e2) if domain=='real' else math.exp(g)*float(bw@np.exp(.5*(1+1/p.mean_precision)*bv))
 num=cfg['numerical'];risk=num['family_risk']/(num['output_ceiling']*2*len(num['checkpoints']));error=dict(residual=r,abs_first_bound=r*e1/risk,second_bound=r*e2/risk,K=128)
 if max(error['abs_first_bound'],error['second_bound'])>num['moment_absolute']:raise ArithmeticError('SBC truth residual unresolved')
 data=np.asarray(z) if domain=='real' else np.exp(z);threshold=2. if domain=='real' else math.exp(1);actions=[[-1.6,1.6]] if domain=='real' else [[math.exp(-1.6),math.exp(1.6)]]
 values=full_targets(np.asarray(w),np.asarray(T),np.asarray(V),domain,threshold,actions,error,np.asarray(z))[0];bounds=enclosures(values,[r,error['abs_first_bound'],error['second_bound'],128,error['score_bound']])
 return data,dict(g=g,weights=w,theta=T,variance=V,labels=labels,counts=counts,residual=r,error=error,values={name:float(values[i]) for i,name in enumerate(FULL)},bounds=bounds,generator='Fresh B2R CRP with independent Gamma rejection; G conditional on latent sample, occupied Dirichlet and residual DP. Not posterior transitions.'),threshold,actions

def jittered_rank(rank,M,rng):return (np.asarray(rank)+rng.random(np.shape(rank)))/(M+1)
def ks_bounds(intervals):
 """Exact extremal one-sample KS statistic over ordered U interval choices."""
 a=np.asarray(intervals,float);n=len(a)
 if a.shape!=(n,2) or not n or np.any(a[:,0]>a[:,1]):raise ValueError('ordered rank U intervals')
 lower=np.sort(a[:,0]);upper=np.sort(a[:,1]);i=np.arange(1,n+1)/n;previous=np.arange(n)/n
 maximum=float(max(np.max(i-lower),np.max(upper-previous)))
 # A lower bound suffices to declare a robust defect; minimum may be larger
 # because choices attaining both one-sided minima need not be joint.
 minimum=max(0.,float(np.max(i-upper)),float(np.max(lower-previous)))
 from scipy.stats import kstwo
 return dict(D_lower=minimum,D_upper=maximum,p_lower=float(kstwo.sf(maximum,n)),p_upper=float(kstwo.sf(minimum,n)),scope='Worst-case missing/ambiguous interval KS; D_lower is a valid lower bound, D_upper exact maximum. Randomized finite-rank U reference is uniform only under exchangeable draws.')
def rank_records(arrays,truth,spec,cfg):
 raw=arrays['raw'];errors=arrays['errors'];N=raw.shape[1];spacing=cfg['SBC']['rank_spacing_outer_states'];indices=N-1-spacing*np.arange(7,-1,-1)
 if indices.min()<0:raise ValueError('too few states for registered rank schedule')
 rows=[];rng=generator(cfg['master_seed'],970,spec['domain']=='positive',spec['replicate']);correlations=[]
 for target in cfg['SBC']['targets']:
  t=FULL.index(target);intervals=[];sensitivity=[]
  for c in range(4):
   for i in indices:
    interval=enclosures(raw[c,i,0,0],errors[c,i,0])[target]
    if not np.isfinite(interval).all():raise ArithmeticError('nonfinite rank interval')
    intervals.append(interval)
   for lag in [32,64,128]:
    x=raw[c,:,0,0,t];cor=float(np.corrcoef(x[:-lag],x[lag:])[0,1]) if len(x)>lag and np.std(x)>0 else None;cor=cor if cor is not None and math.isfinite(cor) else None;correlations.append(dict(target=target,chain=c,lag=lag,correlation=cor))
  rank=interval_rank(truth['bounds'][target],intervals,rng);jitter=float(rng.random());M=len(intervals);U=[(rank[0]+jitter)/(M+1),(rank[1]+jitter)/(M+1)]
  sub=np.asarray(intervals).reshape(4,8,2)[:,::2,:].reshape(16,2);r16=interval_rank(truth['bounds'][target],sub,rng);j16=float(rng.random())
  rows.append(dict(target=target,rank=rank,M=M,U_interval=U,truth_interval=truth['bounds'][target],ambiguous=rank[0]!=rank[1],sensitivity16=dict(rank=r16,U_interval=[(r16[0]+j16)/17,(r16[1]+j16)/17]),posterior_interval_endpoints=intervals))
 return dict(rows=rows,correlations=correlations,indices=indices.tolist(),draws_per_chain=8,actual_spacing_outer_states=spacing,scope='Approximate MCMC SBC; first genuine inner draw only. Four independent chains; correlated within-chain draw limitations retained.')
def power(cfg=None):
 cfg=configuration() if cfg is None else cfg;c=cfg['SBC'];rng=generator(cfg['master_seed'],971,1);B=c['power_repetitions'];n=c['replicates_per_domain'];M=c['rank_draws'];alpha=c['family_alpha']/(2*len(c['targets']));rows=[]
 for a,b in c['alternatives']:
  beta=rng.beta(a,b,(B,n));r=np.minimum(M,np.floor((M+1)*beta).astype(int));u=(r+rng.random(r.shape))/(M+1);rejected=int(sum(kstest(x,'uniform').pvalue<alpha for x in u));p=rejected/B
  missing=[]
  for unknown in [0,1,2]:
   robust=0
   for sample in u:
    intervals=np.column_stack([sample,sample]);intervals[:unknown]=[0.,1.]
    robust+=int(ks_bounds(intervals)['p_upper']<alpha)
   rate=robust/B;missing.append(dict(unknown_ranks=unknown,power=rate,MCSE=math.sqrt(rate*(1-rate)/B)))
  rows.append(dict(a=a,b=b,experiments=B,outer_replicates=n,rejected=rejected,power=p,MCSE=math.sqrt(p*(1-p)/B),unknown_rank_sensitivity=missing,status='PASS' if p>=c['power_min'] else 'UNRESOLVED'))
 r=rng.integers(0,M+1,(B,n));u=(r+rng.random(r.shape))/(M+1);false=int(sum(kstest(x,'uniform').pvalue<alpha for x in u));null=false/B
 # Independent normal-conjugate toy: marginal theta ranks alone can miss a
 # prior-only algorithm; absolute distance to the observed mean detects it.
 theta=rng.normal(size=256);y=theta+rng.normal(size=256)/4;posterior=rng.normal(y[:,None]*16/17,1/math.sqrt(17),(256,32));wrong=rng.normal(size=(256,32));true=np.abs(theta-y);good=(np.abs(posterior-y[:,None])<true[:,None]).sum(axis=1);bad=(np.abs(wrong-y[:,None])<true[:,None]).sum(axis=1)
 goodp=float(kstest(jittered_rank(good,32,rng),'uniform').pvalue);badp=float(kstest(jittered_rank(bad,32,rng),'uniform').pvalue)
 permissible=[k for k in [0,1,2] if all(next(v['power'] for v in r['unknown_rank_sensitivity'] if v['unknown_ranks']==k)>=c['power_min'] for r in rows)]
 return dict(status='PASS' if all(r['status']=='PASS' for r in rows) and permissible and null<=.015 and badp<1e-5 and goodp>.001 else 'UNRESOLVED',rows=rows,maximum_supported_unknown_ranks=max(permissible) if permissible else None,design_selection='Before holdout, choose largest supported unknown-rank allowance from fixed menu0/1/2 using all four gross-defect powers>=.8; never select after scientific outcomes.',per_target_alpha=alpha,null_false_rejection=null,null_experiments=B,data_dependent_toy=dict(independent_datasets=256,known_correct_p=goodp,known_wrong_prior_only_p=badp,scope='Separate software normal-conjugate fixture; not DPM scientific SBC'),scope='Gross discretized-rank alternatives, correct 33-rank randomized reference; no statement about subtle defects or actual model calibration')
