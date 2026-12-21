"""Analytic kernels, conditional linear integration and residual-aware events."""
import math
from functools import lru_cache
import numpy as np
from scipy.special import ndtr,log_ndtr,gammaln
from numpy.polynomial.legendre import leggauss
from .common import CONFIG
from .posterior import variance_draw

def interval_probability(lo,hi):
 lo,hi=np.broadcast_arrays(np.asarray(lo,float),hi)
 if np.any(lo>hi):raise ValueError('ordered Gaussian bounds')
 # Stable same-tail subtraction; no clipping a negative probability to zero.
 a=np.where(lo>0,log_ndtr(-lo),log_ndtr(hi));b=np.where(lo>0,log_ndtr(-hi),log_ndtr(lo))
 with np.errstate(invalid='ignore'):value=np.exp(a)*(-np.expm1(b-a))
 value=np.where(np.isneginf(a),0.,value)
 if not np.isfinite(value).all() or np.any(value<0) or np.any(value>1+1e-14):raise ArithmeticError('unresolved Gaussian probability')
 return value

def partial(theta,v,domain,L=-math.inf,U=math.inf,order=0):
 t,v=np.broadcast_arrays(np.asarray(theta,float),v)
 if np.any(v<=0) or not np.isfinite([t,v]).all() or L>U:raise ValueError('finite component and bounds')
 sd=np.sqrt(v)
 if domain=='positive':
  if U<=0:return np.zeros_like(t)
  lo=-math.inf if L<=0 else math.log(L);hi=math.inf if math.isinf(U) else math.log(U)
  if np.any(order*t+.5*order*order*v>700):raise ArithmeticError('physical moment overflow')
  return np.exp(order*t+.5*order*order*v)*interval_probability((lo-t-order*v)/sd,(hi-t-order*v)/sd)
 if domain!='real' or order not in [0,1,2]:raise ValueError('real orders 0,1,2 only')
 a=(L-t)/sd;b=(U-t)/sd;P=interval_probability(a,b)
 pa=np.exp(-a*a/2)/math.sqrt(2*math.pi);pb=np.exp(-b*b/2)/math.sqrt(2*math.pi)
 if order==0:return P
 if order==1:return t*P+sd*(pa-pb)
 aa=np.zeros_like(a);bb=np.zeros_like(b);np.multiply(a,pa,out=aa,where=np.isfinite(a));np.multiply(b,pb,out=bb,where=np.isfinite(b))
 return (t*t+v)*P+2*t*sd*(pa-pb)+v*(aa-bb)

@lru_cache(maxsize=8)
def base_quadrature(p,nodes=32):
 # Physical-variance integration; compare independent Gamma/mpmath oracle.
 x,w=leggauss(nodes);edges=sorted(set([0.,p.variance_max]+[v for v in [.01,.03,.1,.2,.3,1.,2.] if v<p.variance_max]))
 v=np.concatenate([(x+1)*(b-a)/2+a for a,b in zip(edges[:-1],edges[1:])]);w=np.concatenate([w*(b-a)/2 for a,b in zip(edges[:-1],edges[1:])])
 logp=-(p.variance_shape+1)*np.log(v)-p.variance_scale/v
 weights=w*np.exp(logp-logp.max());weights/=weights.sum()
 return v,weights

def linear_values(theta,v,domain,threshold,action):
 L,U=action
 return np.stack([partial(theta,v,domain,order=1),partial(theta,v,domain,order=2),partial(theta,v,domain,L=threshold),partial(theta,v,domain,L=threshold,order=1),partial(theta,v,domain,L=threshold,order=2),partial(theta,v,domain,L=L,U=U),partial(theta,v,domain,L=L,U=U,order=1)],axis=-1)

def base_linear(g,p,domain,threshold,action,nodes=32):
 v,w=base_quadrature(p,nodes);return w@linear_values(np.full_like(v,g),(1+1/p.mean_precision)*v,domain,threshold,action)

def RB(n,theta,v,g,p,domain,threshold,action):
 values=linear_values(theta,v,domain,threshold,action);base=base_linear(g,p,domain,threshold,action)
 return (n@values+p.alpha*base)/(n.sum()+p.alpha)

def posterior_moment_covariance(n,theta,v,g,p,domain):
 V,w=base_quadrature(p)
 if domain=='real':
  base1=g;base2=g*g+(1+1/p.mean_precision)*float(w@V)
  h11=g*g+float(w@V)/p.mean_precision
  h12=g**3+g*float(w@V)*(1+3/p.mean_precision)
  h22=g**4+g*g*float(w@V)*(2+6/p.mean_precision)+float(w@(V*V))*(1+2/p.mean_precision+3/p.mean_precision**2)
  h1=theta;h2=theta*theta+v
 else:
  B=lambda r,s=None:math.exp((r if s is None else r+s)*g)*float(w@np.exp((.5*r*r*(1+1/p.mean_precision) if s is None else .5*((r+s)**2/p.mean_precision+r*r+s*s))*V))
  base1,base2=B(1),B(2);h11,h12,h22=B(1,1),B(1,2),B(2,2)
  h1=np.exp(theta+v/2);h2=np.exp(2*theta+2*v)
 total=n.sum()+p.alpha;mean=np.array([(n@h1+p.alpha*base1)/total,(n@h2+p.alpha*base2)/total])
 cross=np.array([[n@(h1*h1)+p.alpha*h11,n@(h1*h2)+p.alpha*h12],[n@(h1*h2)+p.alpha*h12,n@(h2*h2)+p.alpha*h22]])/total
 return mean,(cross-np.outer(mean,mean))/(total+1)

def full_population(n,theta,v,g,p,domain,rng):
 top=rng.dirichlet(np.r_[n,p.alpha]);weights=list(top[:-1]);T=list(theta);V=list(v);r=float(top[-1])
 bv,bw=base_quadrature(p);E2=float(bw@(g*g+(1+1/p.mean_precision)*bv)) if domain=='real' else math.exp(2*g)*float(bw@np.exp(2*(1+1/p.mean_precision)*bv))
 Eabs=math.sqrt(E2) if domain=='real' else math.exp(g)*float(bw@np.exp(.5*(1+1/p.mean_precision)*bv))
 risk=CONFIG['numerical']['residual_family_risk']/(CONFIG['numerical']['population_count_ceiling']*len(CONFIG['numerical']['orders'])*len(CONFIG['numerical']['checkpoints']))
 last=0
 for K in CONFIG['numerical']['checkpoints']:
  vv=variance_draw(rng,np.full(K-last,p.variance_shape),np.full(K-last,p.variance_scale),p)
  tt=g+np.sqrt(vv/p.mean_precision)*rng.normal(size=K-last);sticks=rng.beta(1,p.alpha,size=K-last)
  for a,b,c in zip(sticks,tt,vv):weights.append(r*a);T.append(b);V.append(c);r*=1-a
  last=K;b1=r*Eabs/risk;b2=r*E2/risk
  if max(b1,b2)<=CONFIG['numerical']['residual_moment_absolute']:break
 if not np.isfinite([b1,b2]).all() or max(b1,b2)>CONFIG['numerical']['residual_moment_absolute']:raise ArithmeticError('population residual bound unresolved at K128')
 return np.asarray(weights),np.asarray(T),np.asarray(V),dict(residual=r,abs_first_bound=b1,second_bound=b2,risk_per_order_checkpoint=risk,K=K)

def event_enclosure(linear,error,c=.9,eta=.1):
 mu,M2,tail,tail1,tail2,C,A=map(float,linear);r=error['residual'];e=CONFIG['numerical']['CDF_error'];b1=error['abs_first_bound'];b2=error['second_bound']
 mul,muu=mu-b1-e,mu+b1+e;second=(max(0.,M2-e),M2+b2+e)
 squaremax=max(mul*mul,muu*muu);squaremin=0. if mul<=0<=muu else min(mul*mul,muu*muu)
 varlo=max(0.,second[0]-squaremax);varhi=max(0.,second[1]-squaremin)
 Cl,Cu=max(0.,C-e),min(1.,C+r+e)
 if Cl<=0:return dict(lower=False,upper=Cu>=c,mu=[mul,muu],M2=list(second),C=[Cl,Cu],displacement=[None,None],variance=[varlo,varhi])
 ratios=[x/y for x in [A-b1-e,A+b1+e] for y in [Cl,Cu]];dl,du=min(ratios)-muu,max(ratios)-mul
 dmax=max(abs(dl),abs(du));dmin=0. if dl<=0<=du else min(abs(dl),abs(du))
 return dict(lower=bool(Cl>=c and dmax*dmax<=eta*eta*varlo),upper=bool(Cu>=c and dmin*dmin<=eta*eta*varhi),mu=[mul,muu],M2=list(second),C=[Cl,Cu],displacement=[dl,du],variance=[varlo,varhi])

NAMES=['mu','M2','SD','tail_mass','tail_M1','tail_M2','content','displacement','q_lower','q_upper','g','clusters','RB_mu','RB_M2','RB_tail_mass','RB_tail_M2','RB_content','remote_isolated','tail_centered_share']
def evaluate(sampler,seed,threshold,action):
 from ..engines import generator
 rng=generator(seed,sampler.iteration,550);n,t,v=sampler.atoms(rng);rb=RB(n,t,v,sampler.g,sampler.p,sampler.domain,threshold,action)
 w,T,V,error=full_population(n,t,v,sampler.g,sampler.p,sampler.domain,rng)
 linear=w@linear_values(T,V,sampler.domain,threshold,action);mu,M2,tail,tail1,tail2,C,A=linear
 variance=M2-mu*mu
 if variance<=0 or C<=0 or not np.isfinite(linear).all():raise ArithmeticError('invalid full-population moments/content')
 sd=math.sqrt(variance);D=(A/C-mu)/sd;event=event_enclosure(linear,error)
 remote=int(np.argmax(sampler.z));isolated=int(np.sum(sampler.labels==sampler.labels[remote])==1)
 share=(tail2-2*mu*tail1+mu*mu*tail)/variance
 values=np.array([mu,M2,sd,tail,tail1,tail2,C,D,int(event['lower']),int(event['upper']),sampler.g,len(n),rb[0],rb[1],rb[2],rb[4],rb[5],isolated,share])
 if not np.isfinite(values).all():raise ArithmeticError('nonfinite output')
 return values,error,n,t,v
