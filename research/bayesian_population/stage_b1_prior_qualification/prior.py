"""Frozen priors and independent Gamma-coordinate integration; no tuning."""
import math
from dataclasses import asdict
from functools import lru_cache
import numpy as np
from scipy.integrate import quad
from scipy.special import gammaln,gammaincc,gammainccinv
from ..dpm_target_qualification.model import AnalyticalPrior,design_a,cluster_posterior,conditional_variance_quantile
from ..extended_dpm.core import prior as historical_prior
from ..minimax_followup.gamma import log_mass

NAMES=('analytical-A','original','fixed')

def specification(name,domain):
 if domain not in ('real','positive') or name not in NAMES:raise ValueError('registered prior/domain required')
 return design_a(domain) if name=='analytical-A' else AnalyticalPrior(**asdict(historical_prior(name,domain)))

def variance_cdf(v,a,b,p):
 if not math.isfinite(v) or a<=0 or b<=0:raise ValueError('finite variance, positive shape/rate')
 if v<=p.variance_min:return 0.
 if v>=p.variance_max:return 1.
 hi=math.inf if p.variance_min==0 else b/p.variance_min
 return math.exp(log_mass(a,b/v,hi)-log_mass(a,b/p.variance_max,hi))

def variance_inverse(u,a,b,p):
 if not math.isfinite(u) or not 0<u<1 or min(a,b)<=0:raise ValueError('strict interior probability, positive shape/rate')
 lo=b/p.variance_max;hi=math.inf if p.variance_min==0 else b/p.variance_min
 qlo,qhi=gammaincc(a,lo),gammaincc(a,hi)
 target=qhi+u*(qlo-qhi)
 if target>0 and qlo-qhi>1e-14:
  v=b/gammainccinv(a,target)
  if p.variance_min<v<p.variance_max and abs(variance_cdf(float(v),a,b,p)-u)<=2e-12:return float(v)
 v=conditional_variance_quantile(a,b,p,u)
 if not p.variance_min<v<p.variance_max or abs(variance_cdf(v,a,b,p)-u)>2e-12:raise ArithmeticError('binary64 variance quantile unresolved; no clipping')
 return v

@lru_cache(maxsize=2048)
def gamma_expectation(p,coefficient=0.,power=0,a=None,b=None):
 """Integrate T=b/V, independent of the old V-coordinate oracle.

 Returns value and QUADPACK error diagnostic, not outward enclosures.
 """
 a=p.variance_shape if a is None else a;b=p.variance_scale if b is None else b
 if not np.isfinite([coefficient,power,a,b]).all() or min(a,b)<=0:raise ValueError('finite integrand parameters')
 lo=b/p.variance_max;hi=math.inf if p.variance_min==0 else b/p.variance_min
 lognorm=log_mass(a,lo,hi)
 # Endpoint/mode scaling controls both exponential moment and extreme IG tails.
 def logf(t):return (a-1)*math.log(t)-t-gammaln(a)-lognorm+coefficient*b/t+power*math.log(b/t)
 candidates=[lo,max(lo,a-1),max(lo,a+abs(power))]
 if math.isfinite(hi):candidates=[min(hi,x) for x in candidates]
 A=a-1-power;discriminant=A*A-4*coefficient*b
 if discriminant>=0:
  candidates.extend(t for t in [(A-math.sqrt(discriminant))/2,(A+math.sqrt(discriminant))/2] if lo<t<hi)
 peak=max(candidates,key=logf);shift=logf(peak)
 def f(t):
  z=logf(t)-shift
  if z>709:raise ArithmeticError('quadrature scale unresolved')
  return math.exp(z)
 # A finite upper Gamma bound may be hundreds of units from a very sharp
 # lower-endpoint peak for high lognormal moments. Explicit peak/derivative
 # partitions prevent adaptive quadrature from missing that boundary layer.
 slope=A/peak-1-coefficient*b/peak**2
 curvature=-A/peak**2+2*coefficient*b/peak**3
 scale=1/max(abs(slope),math.sqrt(abs(curvature)),1e-6)
 cuts=sorted(set([lo,hi]+[x for k in [1,4,16,64] for x in [peak-k*scale,peak,peak+k*scale] if lo<x<hi]))
 values=[quad(f,left,right,epsabs=2e-13,epsrel=2e-11,limit=300) for left,right in zip(cuts[:-1],cuts[1:])]
 val=math.fsum(x[0] for x in values);err=math.fsum(x[1] for x in values)
 if val<=0 or not np.isfinite([val,err]).all() or err>1e-8*val:raise ArithmeticError('Gamma-coordinate moment quadrature unresolved')
 logval=shift+math.log(val)
 if logval>math.log(np.finfo(float).max):raise ArithmeticError('moment not representable; preserve log-space diagnosis')
 return math.exp(logval),err/val

@lru_cache(maxsize=256)
def predictive(p,domain,order,g=None):
 if not isinstance(order,int) or order not in (1,2,4,8) or domain not in ('real','positive'):raise ValueError('registered moment order/domain')
 if domain=='positive':
  coefficient=.5*order*order*(1+1/p.mean_precision)
  v,e=gamma_expectation(p,coefficient)
  loc=p.center if g is None else g;sg=p.global_sd if g is None else 0.
  return math.exp(order*loc+.5*order*order*sg*sg)*v
 loc=p.center if g is None else g;sg=p.global_sd if g is None else 0.
 # Marginal Gaussian has variance sg²+(1+1/kappa)V.
 value=0.
 for j in range(order//2+1):
  even=math.factorial(2*j)/(2**j*math.factorial(j))
  value+=math.comb(order,2*j)*loc**(order-2*j)*even*sum(math.comb(j,k)*sg**(2*(j-k))*(1+1/p.mean_precision)**k*gamma_expectation(p,power=k)[0] for k in range(j+1))
 return value

def population_identities(p,domain):
 h1=predictive(p,domain,1);h2=predictive(p,domain,2);h4=predictive(p,domain,4)
 if domain=='real':
  ev=gamma_expectation(p,power=1)[0]
  varmu=p.global_sd**2+ev/(p.mean_precision*(p.alpha+1))
  emu2=h1*h1+varmu
 else:
  A=gamma_expectation(p,.5*(1+1/p.mean_precision))[0]
  C=gamma_expectation(p,1+2/p.mean_precision)[0]
  emu2=math.exp(2*p.center+2*p.global_sd**2)*(C+p.alpha*A*A)/(p.alpha+1)
  varmu=emu2-h1*h1
 return dict(E_predictive_1=h1,E_predictive_2=h2,E_predictive_4=h4,E_predictive_8=predictive(p,domain,8),E_population_mean_squared=emu2,Var_population_mean=varmu,E_population_variance=h2-emu2,marginal_predictive_variance=h2-h1*h1)

def absolute_component_first(theta,v):
 from scipy.special import ndtr
 sd=np.sqrt(v);z=np.asarray(theta)/sd
 return sd*np.sqrt(2/math.pi)*np.exp(-z*z/2)+np.asarray(theta)*(2*ndtr(z)-1)

def cluster_diagnostic(x,g,p,domain):
 k,m,a,b=cluster_posterior(x,g,p)
 ev=gamma_expectation(p,power=1,a=a,b=b)[0]
 rec=dict(kappa_n=k,center=m,shape=a,rate=b,conditional_on='fixed synthetic allocation and fixed g; not marginal DP posterior',global_center_weight=p.mean_precision/k,mean_variance=ev)
 if domain=='real':rec.update(predictive_mean=m,predictive_variance=(1+1/k)*ev,predictive_second=m*m+(1+1/k)*ev)
 else:
  rec['predictive_raw_moments']={str(r):math.exp(r*m)*gamma_expectation(p,.5*r*r*(1+1/k),a=a,b=b)[0] for r in [1,2,4]}
 return rec
