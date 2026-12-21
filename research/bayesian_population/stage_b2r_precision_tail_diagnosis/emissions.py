"""Estimator-specific outputs; unchanged B2 transition and frozen prior."""
import math
import numpy as np
from ..engines import generator
from ..stage_b2_posterior_tail_diagnosis.posterior import parameters,variance_draw
from ..stage_b2_posterior_tail_diagnosis.functionals import linear_values,base_linear,base_quadrature,event_enclosure,interval_probability

LINEAR=['mu','M2','tail_mass','tail_M1','tail_M2','content','A']
FULL=['mu','M2','SD','tail_mass','tail_M1','tail_M2','content','A','displacement','tail_centered_share','q_lower','q_upper','score']
def conditional_rb(sampler,n,t,v,threshold,actions):
 ids,n,means,k,a,b=parameters(sampler.z,sampler.labels,sampler.g,sampler.p)
 center=(sampler.p.mean_precision*sampler.g+n*means)/k
 # Integrating theta|v adds v/k to the observation-kernel variance.
 rb=[];rb_atoms=[]
 for action in actions:
  base=base_linear(sampler.g,sampler.p,sampler.domain,threshold,action)
  rb.append((n@linear_values(center,v*(1+1/k),sampler.domain,threshold,action)+sampler.p.alpha*base)/(n.sum()+sampler.p.alpha))
  rb_atoms.append((n@linear_values(t,v,sampler.domain,threshold,action)+sampler.p.alpha*base)/(n.sum()+sampler.p.alpha))
 return np.asarray(rb),np.asarray(rb_atoms)
def population(n,t,v,g,p,domain,rng,numerical):
 top=rng.dirichlet(np.r_[n,p.alpha]);w=list(top[:-1]);T=list(t);V=list(v);r=float(top[-1]);bv,bw=base_quadrature(p)
 e2=float(bw@(g*g+(1+1/p.mean_precision)*bv)) if domain=='real' else math.exp(2*g)*float(bw@np.exp(2*(1+1/p.mean_precision)*bv))
 e1=math.sqrt(e2) if domain=='real' else math.exp(g)*float(bw@np.exp(.5*(1+1/p.mean_precision)*bv))
 risk=numerical['family_risk']/(numerical['output_ceiling']*2*len(numerical['checkpoints']));last=0
 for K in numerical['checkpoints']:
  vv=variance_draw(rng,np.full(K-last,p.variance_shape),np.full(K-last,p.variance_scale),p)
  tt=g+np.sqrt(vv/p.mean_precision)*rng.normal(size=K-last);sticks=rng.beta(1,p.alpha,size=K-last)
  for stick,theta,var in zip(sticks,tt,vv):w.append(r*stick);T.append(theta);V.append(var);r*=1-stick
  last=K;b1=r*e1/risk;b2=r*e2/risk
  if max(b1,b2)<=numerical['moment_absolute']:break
 if not np.isfinite([b1,b2]).all() or max(b1,b2)>numerical['moment_absolute']:raise ArithmeticError('new-stage residual bound unresolved at registered cap')
 return np.asarray(w),np.asarray(T),np.asarray(V),dict(residual=r,abs_first_bound=b1,second_bound=b2,risk_per_order_checkpoint=risk,K=K)
def score(w,t,v,z,halfwidth=.1,residual=0.):
 p=interval_probability((z[:,None]-halfwidth-t[None,:])/np.sqrt(v),(z[:,None]+halfwidth-t[None,:])/np.sqrt(v))@w
 if np.any(p<=0) or not np.isfinite(p).all():raise ArithmeticError('unresolved bin probability')
 # Declared ordinary probability margin, separate from residual risk.
 margin=residual+2e-12
 if np.any(p<=2e-12):raise ArithmeticError('bin log score floating margin unresolved')
 bound=max(float(np.log1p(margin/p).mean()),float((-np.log1p(-2e-12/p)).mean()))
 return float(np.log(p).mean()),bound
def full_targets(w,t,v,domain,threshold,actions,error,z=None):
 rows=[]
 logscore,score_error=score(w,t,v,z,residual=error['residual']) if z is not None else (0.,0.)
 error['score_bound']=score_error
 for action in actions:
  x=w@linear_values(t,v,domain,threshold,action);mu,M2,tail,tail1,tail2,C,A=x;var=M2-mu*mu
  if var<=0 or C<=0 or not np.isfinite(x).all():raise ArithmeticError('invalid full-population variance/content')
  sd=math.sqrt(var);D=(A/C-mu)/sd;inflated=dict(error,abs_first_bound=error['abs_first_bound']+1e-8*max(1,abs(mu),abs(A),abs(tail1)),second_bound=error['second_bound']+1e-8*max(1,abs(M2),abs(tail2)));ev=event_enclosure(x,inflated);share=(tail2-2*mu*tail1+mu*mu*tail)/var
  rows.append([mu,M2,sd,tail,tail1,tail2,C,A,D,share,int(ev['lower']),int(ev['upper']),logscore])
 return np.asarray(rows)
def emit(sampler,seed,threshold,actions,m,numerical,with_score=False):
 # Fresh per-state occupied atoms. Independent child stream for each full G.
 rng=generator(seed,sampler.iteration,801);n,t,v=sampler.atoms(rng);rb,rbatom=conditional_rb(sampler,n,t,v,threshold,actions)
 rows=[];errors=[]
 for j in range(m):
  r=generator(seed,sampler.iteration,802,j);w,T,V,e=population(n,t,v,sampler.g,sampler.p,sampler.domain,r,numerical)
  rows.append(full_targets(w,T,V,sampler.domain,threshold,actions,e,sampler.z if with_score else None));errors.append([e['residual'],e['abs_first_bound'],e['second_bound'],e['K'],e['score_bound']])
 return dict(raw=np.asarray(rows),RB=rb,RB_atoms=rbatom,errors=np.asarray(errors),g=sampler.g,clusters=len(n))

def enclosures(values,error):
 """Moment/ratio bounds for an arbitrary retained finite population."""
 row=np.asarray(values);mu,M2,sd,tail,t1,t2,C,A,D,share,ql,qu,score0=row
 r,b1,b2,K=error[:4];b1+=1e-8*max(1,abs(mu),abs(A),abs(t1));b2+=1e-8*max(1,abs(M2),abs(t2));e=2e-12;linear=np.array([mu,M2,tail,t1,t2,C,A]);ev=event_enclosure(linear,dict(residual=r,abs_first_bound=b1,second_bound=b2))
 vlo,vhi=ev['variance'];slo,shi=math.sqrt(vlo),math.sqrt(vhi)
 if ev['displacement'][0] is None or slo<=0:di=[-math.inf,math.inf]
 else:di=[min(x/y for x in ev['displacement'] for y in [slo,shi]),max(x/y for x in ev['displacement'] for y in [slo,shi])]
 return dict(mu=[mu-b1-e,mu+b1+e],M2=[max(0,M2-1e-8*max(1,M2)-e),M2+b2+e],SD=[slo,shi],tail_mass=[max(0,tail-e),min(1,tail+r+e)],tail_M1=[t1-b1-e,t1+b1+e],tail_M2=[max(0,t2-1e-8*max(1,t2)-e),t2+b2+e],content=[max(0,C-e),min(1,C+r+e)],A=[A-b1-e,A+b1+e],displacement=di,score=[score0-error[4],score0+error[4]] if len(error)>4 else [score0,score0])
