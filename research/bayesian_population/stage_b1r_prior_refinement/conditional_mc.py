"""Prior-only g integration; never data-conditioned or posterior formulas."""
import math
import numpy as np
from scipy.special import ndtr

def multiplier(p,r):
 return math.exp(r*p.center+.5*r*r*p.global_sd**2)

def scaled_CDF(t,bounds,p,scale=1.):
 """Conditional CDF for nonnegative positive-domain homogeneous target.

 bounds are centered-shape value enclosures. t=0 retains ambiguous zeros;
 deterministic g is treated as an interval event, not a fractional CP trial.
 """
 lo,hi=bounds
 if not 0<=lo<=hi or scale<=0 or not math.isfinite(scale):raise ValueError('nonnegative ordered target and scale')
 def F(w,upper=False):
  if t<0:return 0.
  if w==0:return 1.
  if t==0:return 0.
  if p.global_sd==0:return float(scale*math.exp(p.center)*w<=t)
  return float(ndtr((math.log(t/scale)-math.log(w)-p.center)/p.global_sd))
 return [F(hi),F(lo)]

def mean_event(bounds,p,domain,threshold=2.):
 lo,hi=bounds
 if lo>hi:raise ValueError('ordered mean bounds')
 def prob(m):
  if domain=='real':
   cutoff=threshold-m
  elif domain=='positive':
   if threshold<=0:return 1.
   if m<=0:return 0.
   cutoff=math.log(threshold/m)
  else:raise ValueError('domain')
  return float(p.center>cutoff) if p.global_sd==0 else float(ndtr((p.center-cutoff)/p.global_sd))
 return [prob(lo),prob(hi)]

def tail_event(qbounds,p,domain,threshold,tail_mass=.01):
 """P_g(P_F(Y>threshold)>tail_mass | exact shape).

 qbounds bracket Q_shape(1-tail_mass). Increasing g crosses a quantile
 cutoff; residual uncertainty is propagated through these endpoints.
 """
 lo,hi=qbounds
 if not lo<=hi or not 0<tail_mass<1:raise ValueError('valid quantile enclosure')
 if domain=='positive' and threshold<=0:return [1.,1.]
 def prob(q):
  if domain=='real':cutoff=threshold-q
  elif domain=='positive':
   if q<=0:return 0.
   cutoff=math.log(threshold/q)
  else:raise ValueError('domain')
  if p.global_sd==0:return float(p.center>cutoff)
  return float(ndtr((p.center-cutoff)/p.global_sd))
 return [prob(lo),prob(hi)]

def integrated_tail(d,p,threshold,order=0):
 """Analytic one-dimensional g integration of linear tail moment.

 Conditional shape is fixed; convolving g and kernel noise increases
 variance by sg². This does NOT integrate a nonlinear tail-moment share.
 """
 if order not in [0,1,2]:raise ValueError('tail orders 0,1,2')
 from ..distributions import MixtureDraw
 q=MixtureDraw(d.weights,d.loc+p.center,d.variance+p.global_sd**2,d.domain)
 return float(q.interval_raw(threshold,math.inf,order))
