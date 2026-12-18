"""Analytical design A: proper transported restricted-NIG hierarchy.

No fitting entrypoint or model qualification is provided. The author permitted
only theory/engineering. The zero lower variance limit is deliberate and differs
from both frozen priors; existing Prior/defaults are never changed.
"""
from dataclasses import dataclass,asdict,replace
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import gammaln,logsumexp
from ..minimax_followup.gamma import log_mass,conditional_quantile

@dataclass(frozen=True)
class AnalyticalPrior:
 center:float=0.
 global_sd:float=1.
 mean_precision:float=.25
 variance_shape:float=3.
 variance_scale:float=.25
 variance_min:float=0.
 variance_max:float=.25
 alpha:float=1.
 anchor:float=1.
 offset:float=0.
 def __post_init__(self):
  if not np.isfinite(list(asdict(self).values())).all() or self.global_sd<0 or self.variance_min<0 or self.variance_max<=self.variance_min or min(self.mean_precision,self.variance_shape,self.variance_scale,self.alpha,self.anchor)<=0:raise ValueError('proper finite parameters,0<=v_min<v_max required')
 def transformed(self,shift,scale):
  if not np.isfinite([shift,scale]).all() or scale<=0:raise ValueError('finite positive affine transform')
  return replace(self,anchor=scale*self.anchor,offset=shift+scale*self.offset)
def design_a(domain):
 if domain=='positive':return AnalyticalPrior()
 if domain=='real':return AnalyticalPrior(global_sd=2.,variance_max=4.)
 raise ValueError('real or positive domain required')
def log_z(a,b,p):
 if a<=0 or b<=0:raise ValueError('positive shape/rate')
 return log_mass(a,b/p.variance_max,math.inf if p.variance_min==0 else b/p.variance_min)
def cluster_posterior(x,g,p):
 x=np.asarray(x,float)
 if x.ndim!=1 or not np.isfinite(x).all() or not math.isfinite(g):raise ValueError('finite transformed cluster')
 n=len(x);k=p.mean_precision+n;mean=float(x.mean()) if n else g
 ss=float(np.dot(x-mean,x-mean));a=p.variance_shape+n/2;b=p.variance_scale+(ss+p.mean_precision*n*(mean-g)**2/k)/2
 return k,(p.mean_precision*g+float(x.sum()))/k,a,b

def log_cluster(x,g,p):
 n=len(x);k,m,a,b=cluster_posterior(x,g,p)
 if not n:return 0.
 return -n*.5*math.log(2*math.pi)+.5*math.log(p.mean_precision/k)+p.variance_shape*math.log(p.variance_scale)-gammaln(p.variance_shape)+gammaln(a)-a*math.log(b)+log_z(a,b,p)-log_z(p.variance_shape,p.variance_scale,p)
def _variance_expectation(a,b,p,fun):
 mode=min(p.variance_max,max(p.variance_min,b/(a+1)))
 logkernel=lambda v:-(a+1)*math.log(v)-b/v
 base=logkernel(mode)
 def scaled(v):return 0. if v==0 else math.exp(logkernel(v)-base)
 den=quad(scaled,p.variance_min,p.variance_max,epsabs=2e-12,epsrel=2e-12,limit=200)[0]
 num=quad(lambda v:scaled(v)*fun(v),p.variance_min,p.variance_max,epsabs=2e-12,epsrel=2e-12,limit=200)[0]
 if den<=0 or not np.isfinite([den,num]).all():raise ArithmeticError('variance quadrature unresolved')
 return num/den

def log_positive_predictive_moment(order,p,g=None,cluster=None):
 if order<=0 or not isinstance(order,int):raise ValueError('positive integer order')
 if cluster is not None:
  if g is None:raise ValueError('conditional g required for occupied cluster')
  k,m,a,b=cluster_posterior(cluster,g,p);global_term=order*m;vcoef=.5*order**2*(1+1/k)
 else:
  a,b=p.variance_shape,p.variance_scale;global_term=order*(p.center if g is None else g)+(.5*order**2*p.global_sd**2 if g is None else 0);vcoef=.5*order**2*(1+1/p.mean_precision)
 # Factor the largest exponential; avoids unnecessary overflow in quadrature.
 logmoment=global_term+vcoef*p.variance_max+math.log(_variance_expectation(a,b,p,lambda v:math.exp(vcoef*(v-p.variance_max))))
 return logmoment

def physical_positive_moment(order,p,g=None,cluster=None):
 from math import comb
 return sum(comb(order,j)*p.offset**(order-j)*p.anchor**j*(1 if j==0 else math.exp(log_positive_predictive_moment(j,p,g,cluster))) for j in range(order+1))
def conditional_variance_quantile(a,b,p,u):
 # V=b/T reverses Gamma ordering. This is deterministic inversion, no RNG.
 t=conditional_quantile(a,b/p.variance_max,math.inf if p.variance_min==0 else b/p.variance_min,1-u)
 return b/t

def mixture_loglikelihood(data,weights,locations,variances,domain,p):
 y=np.asarray(data,float);w,m,v=map(lambda a:np.asarray(a,float),(weights,locations,variances))
 if domain not in ['real','positive'] or y.ndim!=1 or not np.isfinite(y).all() or w.ndim!=1 or w.shape!=m.shape or w.shape!=v.shape or not np.isfinite([w,m,v]).all() or (w<=0).any() or (v<=0).any() or not math.isclose(float(w.sum()),1.,rel_tol=0,abs_tol=1e-12):raise ValueError('valid normalized finite mixture and data required')
 z=(y-p.offset)/p.anchor
 if domain=='positive':
  if (z<=0).any():raise ValueError('positive transformed observations required')
  z=np.log(z);jac=-np.log(y-p.offset)
 else:jac=np.full(len(y),-math.log(p.anchor))
 logs=np.log(w)[None,:]-.5*(np.log(2*math.pi*v)+(z[:,None]-m)**2/v)
 return float(np.sum(logsumexp(logs,axis=1)+jac))
