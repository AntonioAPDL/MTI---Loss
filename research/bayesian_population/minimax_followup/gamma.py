"""Version2 restricted-Gamma evaluation/inversion, preserving the target.

 Scaled quadrature is a fallback when SciPy P/Q subtraction is unreliable.
 Each fallback integrates a bounded peak on t in[0,1], not an underflowed mass.
 """
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import gammainc,gammaincc,gammaln,gammaincinv,gammainccinv
from scipy.optimize import brentq
COUNTS=dict(fast=0,quadrature=0,quantile=0)
def _integral(fun,T):
 if T<=0:return -math.inf
 value,error=quad(fun,0,T,epsabs=2e-13*min(T,1),epsrel=2e-13,limit=200)
 if value<=0 or not math.isfinite(value) or error>1e-10*value:raise ArithmeticError('scaled Gamma quadrature unresolved')
 return math.log(value)
def _left(a,lo,hi):
 scale=1/max(a-hi,min(a,math.sqrt(a)))
 top=math.inf if lo==0 else math.log1p((hi-lo)/lo)/scale
 T=1 if math.isinf(top) else top/(1+top)
 def fun(t):
  if t==1:return 0.
  u=t/(1-t);v=scale*u
  exponent=-a*v+hi*(-math.expm1(-v))-2*math.log1p(-t)
  return math.exp(exponent) if exponent>-745 else 0.
 return a*math.log(hi)-hi-gammaln(a)+math.log(scale)+_integral(fun,T)
def _right(a,lo,hi):
 scale=1/max(1-(a-1)/lo,1/math.sqrt(max(a,1)))
 top=(hi-lo)/scale;T=1 if math.isinf(top) else top/(1+top)
 def fun(t):
  if t==1:return 0.
  x=scale*t/(1-t)
  exponent=(a-1)*math.log1p(x/lo)-x-2*math.log1p(-t)
  return math.exp(exponent) if exponent>-745 else 0.
 return (a-1)*math.log(lo)-lo-gammaln(a)+math.log(scale)+_integral(fun,T)
def log_mass(a,lo,hi,force_quadrature=False):
 a,lo,hi=map(float,(a,lo,hi))
 if not math.isfinite(a) or a<=0 or not math.isfinite(lo) or lo<0 or math.isnan(hi) or hi<=lo:raise ValueError('shape>0,0<=lo<hi required')
 if not force_quadrature:
  pl,ph=gammainc(a,lo),gammainc(a,hi);ql,qh=gammaincc(a,lo),gammaincc(a,hi)
  high,low=(ph,pl) if pl<.5 else (ql,qh);z=high-low
  if z>1e-250 and z>=1e-4*high:
   COUNTS['fast']+=1;return math.log(z)
 COUNTS['quadrature']+=1
 if hi<=a:return _left(a,lo,hi)
 if lo>=a:return _right(a,lo,hi)
 return float(np.logaddexp(_left(a,lo,a),_right(a,a,hi)))
def log_z(a,b,p):
 a,b=np.broadcast_arrays(np.asarray(a,float),np.asarray(b,float))
 out=np.empty(a.shape)
 for i in np.ndindex(a.shape):out[i]=log_mass(a[i],b[i]/p.variance_max,b[i]/p.variance_min)
 return out
def conditional_quantile(a,lo,hi,u):
 """Gamma quantile conditional on lo<T<hi; u is strictly interior."""
 if not 0<u<1:raise ValueError('interior quantile probability required')
 full=log_mass(a,lo,hi);target=math.log(u);COUNTS['quantile']+=1
 def fun(x):
  if x<=lo:return -math.inf
  if x>=hi:return -target
  return log_mass(a,lo,x)-full-target
 # A finite high bracket is needed if the upper support is infinite.
 top=hi
 if math.isinf(top):
  top=max(lo+1,a+10*math.sqrt(a)+10)
  while fun(top)<0:top=2*top+1
 root=brentq(fun,lo,top,xtol=5e-324,rtol=4*np.finfo(float).eps,maxiter=200)
 # Choose the best nearby representable endpoint. Very narrow intervals may
 # still have no binary64 quantile attaining a prescribed CDF error; callers
 # must use/check the returned coordinate's CDF, not infer accuracy from xtol.
 candidates=[root];left=right=root
 for _ in range(16):
  left=np.nextafter(left,-np.inf);right=np.nextafter(right,np.inf)
  if lo<left<hi:candidates.append(left)
  if lo<right<hi:candidates.append(right)
 return min(candidates,key=lambda x:abs(math.expm1(fun(x))*u))
def truncated_ig(rng,shape,rate,low,high):
 a,b=np.broadcast_arrays(np.asarray(shape,float),np.asarray(rate,float));out=np.empty(a.shape)
 if not 0<low<high:raise ValueError('positive variance bounds required')
 for index in np.ndindex(a.shape):
  aa,bb=float(a[index]),float(b[index])
  if aa<=0 or bb<=0 or not np.isfinite([aa,bb]).all():raise ValueError('positive finite shape/rate')
  l,h=bb/high,bb/low;pl,ph=gammainc(aa,l),gammainc(aa,h);ql,qh=gammaincc(aa,l),gammaincc(aa,h);u=rng.random()
  if pl<.5 and ph-pl>1e-14:t=gammaincinv(aa,pl+(ph-pl)*u)
  elif ql-qh>1e-14:t=gammainccinv(aa,qh+(ql-qh)*u)
  else:t=conditional_quantile(aa,l,h,u)
  if not l<=t<=h or not math.isfinite(t):raise ArithmeticError('conditional Gamma sample outside support')
  out[index]=bb/t
 return out
