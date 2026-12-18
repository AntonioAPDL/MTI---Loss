"""Exact-rational opt-in reliability utilities; no default policy changes."""
import math
from fractions import Fraction
import numpy as np
import mpmath as mp
def rational(x):
 return x if isinstance(x,Fraction) else Fraction(str(x))
def threshold(c,eta):
 c,e=map(rational,(c,eta))
 if not 0<c<1 or e<0:raise ValueError('0<c<1 and finite eta>=0 required')
 return max(c,1/(1+e*e))
def reliability(c,eta,n):
 if isinstance(n,bool) or not isinstance(n,int) or n<1:raise ValueError('positive integer n required')
 return 1-threshold(c,eta)**n
def minimum_n(c,eta,delta):
 rho=threshold(c,eta);delta=rational(delta)
 if not 0<delta<1:raise ValueError('0<delta<1 required')
 if rho==1:return math.inf
 with mp.workdps(100):
  rr=mp.mpf(rho.numerator)/rho.denominator;dd=mp.mpf(delta.numerator)/delta.denominator
  n=int(mp.ceil(mp.log(dd)/mp.log(rr)))
 if n>1000000:raise ValueError('exact-rational utility cap1000000; use theorem/log calculation for larger n')
 while rho**n>delta:n+=1
 while n>1 and rho**(n-1)<=delta:n-=1
 return n
def anchored_interval(data,anchor=0):
 """Exact rational endpoints for finite binary64 observations/anchor.

 The anchor must be fixed or trained independently. The function cannot infer
 its provenance. Fractions avoid endpoint overflow near binary64 limits.
 """
 x=np.asarray(data,float)
 if x.ndim!=1 or not len(x) or not np.isfinite(x).all() or not math.isfinite(float(anchor)):raise ValueError('finite nonempty vector and independent finite anchor required')
 a=Fraction.from_float(float(anchor));r=max(abs(Fraction.from_float(float(y))-a) for y in x)
 return a-r,a+r
def lower_support_interval(data,lower):
 x=np.asarray(data,float)
 if x.ndim!=1 or not len(x) or not np.isfinite(x).all() or not math.isfinite(float(lower)) or (x<lower).any():raise ValueError('known finite lower support must bound data')
 return Fraction.from_float(float(lower)),Fraction.from_float(float(x.max()))
def ordinary_range_content_guarantee(c,n):
 c=rational(c)
 if not 0<c<1 or n<2:raise ValueError('0<c<1,n>=2')
 return 1-n*c**(n-1)+(n-1)*c**n
def contamination(e,b,V,Delta):
 if not 0<e<1 or V<0 or V+e*(1-e)*Delta*Delta<=0:raise ValueError('valid positive mixture variance required')
 return (b-e*Delta)/math.sqrt(V+e*(1-e)*Delta*Delta)
def derivative(e,b,V,Delta):
 den=V+e*(1-e)*Delta*Delta
 if not 0<e<1 or V<0 or den<=0:raise ValueError('valid mixture variance required')
 return -(e*V+e*(1-e)*b*Delta)/den**1.5
def separation_set(e,b,V,eta):
 """Exact coefficient/discriminant classification, high-precision root values.

 Intersect with the desired separation/support-exclusion domain separately.
 If V=0, Delta=0 is always excluded by positive-variance requirements.
 """
 e,b,V,h=map(rational,(e,b,V,eta))
 if not 0<e<1 or V<0 or h<0:raise ValueError('valid mixture parameters required')
 A=e*(e-h*h*(1-e));B=-2*e*b;C=b*b-h*h*V;disc=B*B-4*A*C
 rec=dict(A=str(A),B=str(B),C=str(C),discriminant=str(disc),exclude_zero_variance_separation=bool(V==0))
 if A==0:
  if B==0:return dict(rec,kind='all' if C<=0 else 'none',roots=[])
  return dict(rec,kind='left_halfline' if B>0 else 'right_halfline',roots=[str(-C/B)])
 if disc<0:return dict(rec,kind='all' if A<0 else 'none',roots=[])
 with mp.workdps(90):
  f=lambda x:mp.mpf(x.numerator)/x.denominator
  roots=sorted([(-f(B)-mp.sqrt(f(disc)))/(2*f(A)),(-f(B)+mp.sqrt(f(disc)))/(2*f(A))])
  return dict(rec,kind=('singleton' if disc==0 else 'interval') if A>0 else 'all' if disc==0 else 'exterior',roots=[mp.nstr(x,80) for x in roots])
