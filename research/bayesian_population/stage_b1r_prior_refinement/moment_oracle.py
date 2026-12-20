"""Exact prior moment/covariance algebra, with independent high-precision checks."""
import math
from functools import lru_cache
import numpy as np
from .common import OUT,SOURCE,write,sha,git
from ..stage_b1_prior_qualification.prior import specification,gamma_expectation

def normal_moment(r,mean=0.,variance=1.):
 if not isinstance(r,int) or r<0 or variance<0:raise ValueError('nonnegative integer moment/order')
 return math.fsum(math.comb(r,2*j)*math.factorial(2*j)/(2**j*math.factorial(j))*variance**j*mean**(r-2*j) for j in range(r//2+1))

def h_coeff(r):
 return [(j,math.comb(r,2*j)*math.factorial(2*j)/(2**j*math.factorial(j))) for j in range(r//2+1)]

@lru_cache(maxsize=1024)
def base(p,domain,r,s=None):
 if r<0 or (s is not None and s<0):raise ValueError('nonnegative moment')
 if domain=='positive':
  coefficient=.5*r*r*(1+1/p.mean_precision) if s is None else .5*((r+s)**2/p.mean_precision+r*r+s*s)
  return gamma_expectation(p,coefficient)[0]
 if domain!='real':raise ValueError('registered domain')
 if s is None:
  if r%2:return 0.
  return normal_moment(r)*(1+1/p.mean_precision)**(r/2)*gamma_expectation(p,power=r/2)[0]
 if (r+s)%2:return 0.
 coefficient=math.fsum(a*b*normal_moment(r+s-2*j-2*k)*p.mean_precision**(-(r+s-2*j-2*k)/2) for j,a in h_coeff(r) for k,b in h_coeff(s))
 return coefficient*gamma_expectation(p,power=(r+s)/2)[0]

def centered_cross(p,domain,r,s):
 return (base(p,domain,r,s)+p.alpha*base(p,domain,r)*base(p,domain,s))/(p.alpha+1)

def oracle(name,domain,r):
 p=specification(name,domain)
 if domain=='positive':
  m0=base(p,domain,r);h2=base(p,domain,r,r)
  eg=math.exp(r*p.center+.5*r*r*p.global_sd**2);eg2=math.exp(2*r*p.center+2*r*r*p.global_sd**2)
  atomvar=h2-m0*m0;centeredvar=atomvar/(p.alpha+1)
  mean=eg*m0;rawvar=eg2*centeredvar+(eg2-eg*eg)*m0*m0;cmvar=eg*eg*centeredvar
  # Conditional on normalized deterministic-prefix weights, each population
  # has variance S2*shape_coefficient + global_coefficient.
  raw_shape=eg2*atomvar;globalvar=(eg2-eg*eg)*m0*m0;cm_shape=eg*eg*atomvar
  return dict(prior=name,domain=domain,order=r,mean=mean,centered_mean=m0,
   base_H_hr_squared=h2,base_H_h2r=base(p,domain,2*r),centered_population_variance=centeredvar,
   raw_population_moment_variance=rawvar,CM_population_variance=cmvar,
   CM_to_raw_variance_ratio=cmvar/rawvar if rawvar>0 else 0.,global_multiplier_CV_squared=math.expm1(r*r*p.global_sd**2),
   centered_population_moment_CV_squared=centeredvar/(m0*m0),
   raw_shape_variance_coefficient=raw_shape,raw_global_variance_coefficient=globalvar,CM_shape_variance_coefficient=cm_shape,
   unit='E[(Y-o)^r], s=1 in generic bank; offsets expanded separately',finite_mean=True,finite_variance=True)
 coeff=[math.comb(r,i)*normal_moment(r-i,p.center,p.global_sd**2) for i in range(r+1)]
 mh=[base(p,domain,i) for i in range(r+1)]
 mean=math.fsum(a*m for a,m in zip(coeff,mh))
 cm_shape=math.fsum(coeff[i]*coeff[j]*(base(p,domain,i,j)-mh[i]*mh[j]) for i in range(r+1) for j in range(r+1))
 raw_shape=math.fsum(math.comb(r,i)*math.comb(r,j)*normal_moment(2*r-i-j,p.center,p.global_sd**2)*(base(p,domain,i,j)-mh[i]*mh[j]) for i in range(r+1) for j in range(r+1))
 global2=math.fsum(math.comb(r,i)*math.comb(r,j)*normal_moment(2*r-i-j,p.center,p.global_sd**2)*mh[i]*mh[j] for i in range(r+1) for j in range(r+1))
 globalvar=global2-mean*mean
 rawvar=raw_shape/(p.alpha+1)+globalvar;cmvar=cm_shape/(p.alpha+1)
 return dict(prior=name,domain=domain,order=r,mean=mean,centered_mean=base(p,domain,r),
  base_H_hr_squared=base(p,domain,r,r),base_H_h2r=base(p,domain,2*r),
  raw_population_moment_variance=rawvar,CM_population_variance=cmvar,
  CM_to_raw_variance_ratio=cmvar/rawvar if rawvar>0 else 0.,
  raw_shape_variance_coefficient=raw_shape,raw_global_variance_coefficient=globalvar,CM_shape_variance_coefficient=cm_shape,
  unit='E[Y^r], o=0,s=1; real normal polynomial integration',finite_mean=True,finite_variance=True)

def CM_component_values(d,p,r):
 """Per-atom g-integrated moment: weights must be independent of centered atoms."""
 t,v=d.loc,d.variance
 if d.domain=='positive':return np.exp(r*t+.5*r*r*v+r*p.center+.5*r*r*p.global_sd**2)
 return np.asarray([normal_moment(r,float(m)+p.center,float(var)+p.global_sd**2) for m,var in zip(t,v)])

def independent_v_expectation(p,coefficient=0.,power=0,dps=70):
 """mpmath integrates V directly; primary uses SciPy Gamma coordinates."""
 import mpmath as mp
 with mp.workdps(dps):
  a,b,lo,hi=map(mp.mpf,map(str,[p.variance_shape,p.variance_scale,p.variance_min,p.variance_max]))
  norm=mp.gammainc(a,b/hi,mp.inf if lo==0 else b/lo)
  if coefficient==0:
   val=b**power*mp.gammainc(a-power,b/hi,mp.inf if lo==0 else b/lo)/norm
  else:
   coefficient=mp.mpf(str(coefficient));power=mp.mpf(str(power))
   def logf(v):return a*mp.log(b)-mp.log(norm)-(a+1)*mp.log(v)-b/v+coefficient*v+power*mp.log(v)
   points=sorted(set([lo,hi]+[mp.mpf(str(x)) for x in [.0009,.003,.01,.03,.1,.2,.25,.5,.75,1,2,3] if lo<mp.mpf(str(x))<hi]))
   peak=max(logf(v) for v in points if v>0)
   val=mp.exp(peak)*mp.fsum(mp.quad(lambda v:mp.exp(logf(v)-peak) if v else 0,[left,right]) for left,right in zip(points[:-1],points[1:]))
  return float(val)

def independent_h2(p,domain,r):
 """Different path: conditional Gaussian moment of two observations via 2D polynomial."""
 if domain=='positive':
  return independent_v_expectation(p,.5*((2*r)**2/p.mean_precision+2*r*r))
 # Isserlis for two centered jointly normal observations with variances
 # v(1+1/kappa), covariance v/kappa, via coefficient of bivariate MGF.
 coefficient=0.
 for cross in range(r+1):
  if (r-cross)%2:continue
  pairs=(r-cross)//2
  coefficient+=math.factorial(r)**2/(math.factorial(cross)*math.factorial(pairs)**2)*(.5*(1+1/p.mean_precision))**(2*pairs)*(1/p.mean_precision)**cross
 return coefficient*independent_v_expectation(p,power=r)

def main():
 rows=[];checks=[]
 for domain in ['real','positive']:
  for name in ['analytical-A','original','fixed']:
   p=specification(name,domain)
   for r in [1,2,4]:
    row=oracle(name,domain,r);rows.append(row)
    coefficient=.5*r*r*(1+1/p.mean_precision) if domain=='positive' else 0
    direct=independent_v_expectation(p,coefficient,power=0 if domain=='positive' else r/2) if domain=='positive' or r%2==0 else 0.
    ref=direct if domain=='positive' else (normal_moment(r)*(1+1/p.mean_precision)**(r/2)*direct if r%2==0 else 0.)
    h2=independent_h2(p,domain,r)
    errors=[abs(ref-base(p,domain,r))/max(1,abs(ref)),abs(h2-base(p,domain,r,r))/max(1,abs(h2))]
    if max(errors)>1e-8:raise ArithmeticError(('independent moment oracle mismatch',name,domain,r,errors))
    checks.append(dict(prior=name,domain=domain,order=r,relative_errors=errors,status='PASS',reference='mpmath 70-digit V-coordinate quadrature; real bivariate MGF coefficient',formal_outward=False))
 write('ORACLES.json',dict(status='PASS',source_commit=git('rev-parse','HEAD'),rows=rows,checks=checks,scope='New analytic prior targets; historical 60 raw mean-precision failures unchanged',
  global_scale_example=dict(r=4,sg=1,CV_squared=math.expm1(16),plain_MC_N_for_relative_MCSE_point1=math.expm1(16)/.1**2)))
 print('18 analytical moment/variance rows; independent 70-digit checks PASS',flush=True)
