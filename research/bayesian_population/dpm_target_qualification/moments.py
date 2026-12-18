"""Analytic Gaussian/lognormal interval moments in physical units.

Floating query implementation with independently checked fixtures, not a formal
outward-rounded interval certificate. Extreme cancellation/overflow remains a
separate numerical qualification issue; no probability clamping is performed.
"""
import math
from math import comb
import numpy as np
from scipy.special import ndtr

def probability(a,b):
 if a>b:raise ValueError('ordered standardized endpoints required')
 return float(ndtr(-a)-ndtr(-b)) if a>0 else float(ndtr(b)-ndtr(a))
def raw_interval(lower,upper,m,v,order=0,domain='real',offset=0.,anchor=1.):
 if order not in range(5) or domain not in ['real','positive'] or v<=0 or anchor<=0 or not np.isfinite([m,v,offset,anchor]).all() or math.isnan(lower) or math.isnan(upper) or lower>upper:raise ValueError('valid moment/domain/units/support required')
 if lower==upper:return 0.
 sd=math.sqrt(v)
 if domain=='positive':
  z=lambda y:math.log((y-offset)/anchor) if y>offset else -math.inf
  a,b=z(lower),z(upper)
  def unshifted(k):return math.exp(k*m+.5*k*k*v)*probability((a-m-k*v)/sd,(b-m-k*v)/sd)
  return math.fsum(comb(order,k)*offset**(order-k)*anchor**k*unshifted(k) for k in range(order+1))
 a,b=(lower-offset-anchor*m)/(anchor*sd),(upper-offset-anchor*m)/(anchor*sd)
 phi=lambda z:math.exp(-z*z/2)/math.sqrt(2*math.pi) if math.isfinite(z) else 0.
 term=lambda z,p:z**p*phi(z) if math.isfinite(z) else 0.
 H=[probability(a,b)]
 if order:H.append(phi(a)-phi(b))
 for k in range(2,order+1):H.append(term(a,k-1)-term(b,k-1)+(k-1)*H[k-2])
 center=offset+anchor*m;scale=anchor*sd
 return math.fsum(comb(order,k)*center**(order-k)*scale**k*H[k] for k in range(order+1))
def mixture_moments(weights,locations,variances,domain='real',offset=0.,anchor=1.):
 w,m,v=map(lambda x:np.asarray(x,float),(weights,locations,variances))
 if w.ndim!=1 or w.shape!=m.shape or w.shape!=v.shape or not len(w) or not np.isfinite([w,m,v]).all() or (w<=0).any() or (v<=0).any() or not math.isclose(float(w.sum()),1.,rel_tol=0,abs_tol=1e-12) or domain not in ['real','positive'] or anchor<=0:raise ValueError('positive normalized finite mixture required')
 means=m if domain=='real' else np.exp(m+v/2)
 variance=v if domain=='real' else np.exp(2*m+v)*np.expm1(v)
 center=math.fsum(float(a*b) for a,b in zip(w,means));within=math.fsum(float(a*b) for a,b in zip(w,variance));between=math.fsum(float(a*(b-center)**2) for a,b in zip(w,means))
 rec=dict(mean=offset+anchor*center,variance=anchor**2*(within+between),within_variance=anchor**2*within,between_variance=anchor**2*between)
 if not np.isfinite(list(rec.values())).all():raise ArithmeticError('unrepresentable moments')
 return rec
