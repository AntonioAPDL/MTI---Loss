"""Independent stationary-point search and scalar multiprecision references."""
import math
import numpy as np
from scipy.special import ndtr,ndtri
from scipy.optimize import brentq

def stationary_reference(d,c=.9,eta=.1):
 """Independent candidate search; not a proof all stationary roots were found.

 Combined with the primary global lower envelope this is an L1 comparison.
 No primary Law/Envelope/window/solver helper is called.
 """
 w,t,v=d.weights,d.loc,d.variance;s=np.sqrt(v)
 means=t if d.domain=='real' else np.exp(t+v/2)
 variances=v if d.domain=='real' else np.exp(2*t+v)*np.expm1(v)
 mu=math.fsum(float(a*b) for a,b in zip(w,means))
 sigma=math.sqrt(math.fsum(float(a*b) for a,b in zip(w,variances+(means-mu)**2)))
 cache={}
 def q(p):
  if p==0:return -math.inf if d.domain=='real' else 0.
  if p==1:return math.inf
  if p in cache:return cache[p]
  candidates=t+s*ndtri(p);lo,hi=float(candidates.min()),float(candidates.max())
  def f(z):return float(ndtr((z-t)/s)@w-p) if p<=.5 else float((1-p)-ndtr((t-z)/s)@w)
  z=lo if lo==hi else brentq(f,lo,hi,xtol=max(1e-300,1e-14*float(s.min())),rtol=4*np.finfo(float).eps)
  ans=z if d.domain=='real' else math.exp(z);cache[p]=ans;return ans
 def stats(u):
  lo,hi=q(u),q(min(1,u+c))
  zl=(lo-t)/s if d.domain=='real' else (math.log(lo)-t)/s if lo>0 else np.full_like(t,-math.inf)
  zh=(hi-t)/s if d.domain=='real' else (math.log(hi)-t)/s
  mass=np.where(zl>=0,ndtr(-zl)-ndtr(-zh),ndtr(zh)-ndtr(zl))
  if d.domain=='real':
   first=t*mass+s*(np.exp(-zl*zl/2)-np.exp(-zh*zh/2))/math.sqrt(2*math.pi)
  else:
   a,b=zl-s,zh-s
   shifted=np.where(a>=0,ndtr(-a)-ndtr(-b),ndtr(b)-ndtr(a))
   first=means*shifted
  displacement=(math.fsum(float(a*b) for a,b in zip(w,first))/c-mu)/sigma
  def density(x):
   z=(x-t)/s if d.domain=='real' else (math.log(x)-t)/s if x>0 else np.full_like(t,-math.inf)
   result=float(np.exp(-z*z/2)/(s*math.sqrt(2*math.pi))@w)
   return result if d.domain=='real' else result/x if x>0 else 0.
  fl,fh=density(lo),density(hi)
  derivative=(1/fh if fh else 1e300)-(1/fl if fl else 1e300)
  return (hi-lo)/sigma,displacement,derivative
 end=1-c;eps=1e-12
 low,high=eps,end-eps
 def root_shift(target):
  if stats(low)[1]>=target:return 0.
  if stats(high)[1]<=target:return end
  return float(brentq(lambda u:stats(float(u))[1]-target,low,high,xtol=1e-13))
 feasible=[root_shift(-eta),root_shift(eta)]
 mesh=np.linspace(low,high,129);deriv=[stats(float(u))[2] for u in mesh]
 candidates=[low,high,*feasible]
 for a,b,fa,fb in zip(mesh[:-1],mesh[1:],deriv[:-1],deriv[1:]):
  if fa<=0<=fb:
   candidates.append(float(brentq(lambda u:stats(float(u))[2],float(a),float(b),xtol=1e-13)))
 free=min([(stats(u)[0],u) for u in candidates if math.isfinite(stats(u)[0])])
 valid=[(stats(u)[0],u) for u in candidates if feasible[0]-1e-13<=u<=feasible[1]+1e-13 and abs(stats(u)[1])<=eta+1e-10]
 if not valid:raise ArithmeticError('independent reference found no feasible candidate')
 con=min(valid)
 return dict(width_sigma=con[0],free_width_sigma=free[0],price_sigma=con[0]-free[0],
  constrained_u=con[1],free_u=free[1],stationary_roots=sum(1 for u in candidates[4:]),
  scope='Independent finite-prefix 129-cell stationary-density/feasibility search; not global certificate')

def mp_window(d,u,c,dps=70):
 """Scalar mpmath inverse and moments, independent of all float helpers."""
 import mpmath as mp
 with mp.workdps(dps):
  w,t,v=[[mp.mpf(str(x)) for x in a] for a in [d.weights,d.loc,d.variance]]
  total=mp.fsum(w);w=[x/total for x in w];sd=[mp.sqrt(x) for x in v]
  Phi=lambda x:mp.erfc(-x/mp.sqrt(2))/2
  means=t if d.domain=='real' else [mp.exp(a+b/2) for a,b in zip(t,v)]
  var=v if d.domain=='real' else [mp.exp(2*a+b)*mp.expm1(b) for a,b in zip(t,v)]
  mu=mp.fsum(a*b for a,b in zip(w,means));sigma=mp.sqrt(mp.fsum(a*(b+(m-mu)**2) for a,b,m in zip(w,var,means)))
  u=mp.mpf(str(u));c=mp.mpf(str(c))
  def q(p):
   if p==0:return -mp.inf if d.domain=='real' else mp.mpf(0)
   if p>=1:return mp.inf
   normalq=mp.sqrt(2)*mp.erfinv(2*p-1)
   lo=min(a+b*normalq for a,b in zip(t,sd));hi=max(a+b*normalq for a,b in zip(t,sd))
   for _ in range(250):
    mid=(lo+hi)/2;f=mp.fsum(a*Phi((mid-b)/s) for a,b,s in zip(w,t,sd))
    if f<p:lo=mid
    else:hi=mid
    xlo,xhi=(lo,hi) if d.domain=='real' else (mp.exp(lo),mp.exp(hi))
    if xhi-xlo<mp.mpf('1e-12')*sigma:break
   else:raise ArithmeticError('independent high-precision inverse exhausted')
   return (lo+hi)/2 if d.domain=='real' else mp.exp((lo+hi)/2)
  a,b=q(u),q(u+c)
  if not mp.isfinite(a) or not mp.isfinite(b):raise ArithmeticError('unbounded reference window')
  mass=mp.mpf(0);first=mp.mpf(0)
  for weight,theta,variance,s in zip(w,t,v,sd):
   za=(a-theta)/s if d.domain=='real' else (mp.log(a)-theta)/s
   zb=(b-theta)/s if d.domain=='real' else (mp.log(b)-theta)/s
   p=Phi(zb)-Phi(za);mass+=weight*p
   if d.domain=='real':
    f=theta*p+s*(mp.exp(-za*za/2)-mp.exp(-zb*zb/2))/mp.sqrt(2*mp.pi)
   else:f=mp.exp(theta+variance/2)*(Phi(zb-s)-Phi(za-s))
   first+=weight*f
  return dict(normalized_width=float((b-a)/sigma),displacement=float((first/c-mu)/sigma),
   content=float(mass),lower_normalized=float((a-mu)/sigma),upper_normalized=float((b-mu)/sigma),
   reference_dps=dps,method='mpmath scalar erf, independent inverse bisection and direct partial moments')
