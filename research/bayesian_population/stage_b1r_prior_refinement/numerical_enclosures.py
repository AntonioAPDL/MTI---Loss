"""Centered finite-mixture queries and conditional full-population envelopes.

All bounds in this module use ordinary floating transcendental inputs (L1),
not formally outward-rounded interval arithmetic (L2).
"""
import math
import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr,ndtri,log_ndtr,logsumexp
from .common import CONFIG
from .moment_oracle import base
from ..distributions import MixtureDraw,normal_mass
from ..stage_b1_prior_qualification.prior import specification

def divide_interval(a,b):
 if a[0]>a[1] or b[0]>b[1] or b[0]<=0:raise ValueError('ordered numerator and positive denominator')
 x=[v/s for v in a for s in b]
 return [min(x),max(x)]

def residual_enclosure(pop,delta):
 if not 0<delta<1 or not 0<=pop.residual<1:raise ValueError('valid residual risk/mass')
 p=specification(pop.ident[1],pop.ident[0]);d=pop.centered();r=pop.residual;k=1-r
 m2=base(p,pop.ident[0],2)
 moments={1:math.sqrt(m2) if pop.ident[0]=='real' else base(p,'positive',1),2:m2,4:base(p,pop.ident[0],4)}
 A={q:r*moments[q]/delta for q in [1,2,4]}
 mu=[k*d.mu-A[1],k*d.mu+A[1]]
 if pop.ident[0]=='positive':mu[0]=k*d.mu
 second=k*(d.sigma*d.sigma+d.mu*d.mu)
 sqlo=0 if mu[0]<=0<=mu[1] else min(x*x for x in mu);sqhi=max(x*x for x in mu)
 var=[max(0,second-sqhi),max(0,second+A[2]-sqlo)]
 # Explicit practical floating allowance; not a rigorous transcendental bound.
 eps=1e-12*max(d.sigma,abs(d.mu),1e-100)
 mu=[mu[0]-eps,mu[1]+eps]
 sd=[max(0,math.sqrt(var[0])-eps),math.sqrt(var[1])+eps]
 return dict(mu=mu,sd=sd,omitted_abs={str(q):v for q,v in A.items()},residual=r,delta_per_order=delta,
  scope='Conditional Markov remainder; explicit ordinary-floating allowance, not L2',
  standardized_mu=[(x-d.mu)/d.sigma for x in mu],relative_sd=[x/d.sigma for x in sd],
  displacement_w2=2*math.sqrt((1-.9)/.9)*math.sqrt(2*r*(d.mu*d.mu+d.sigma*d.sigma)+2*A[2])/d.sigma)

class Law:
 """SD-normalized queries; positive quantiles inverted in log coordinates."""
 def __init__(self,d):
  if not isinstance(d,MixtureDraw):raise ValueError('continuous Gaussian/lognormal mixture required; atoms/gaps use discrete API')
  self.d=d;self.domain=d.domain;self.w=d.weights;self.t=d.loc;self.v=d.variance;self.sd=d.sd
  # Work in kernel physical coordinate before user's offset/unit transform.
  self.base=MixtureDraw(d.weights,d.loc,d.variance,d.domain)
  self.mu=self.base.mu;self.sigma=self.base.sigma;self.cache={};self.max_CDF_residual=0.
  self.support=-math.inf if d.domain=='real' else -self.mu/self.sigma
 def to_x(self,z):
  return (z-self.mu)/self.sigma if self.domain=='real' else (math.exp(z)-self.mu)/self.sigma
 def to_z(self,x):
  y=self.mu+self.sigma*x
  return y if self.domain=='real' else (math.log(y) if y>0 else -math.inf)
 def q(self,p):
  if not math.isfinite(p) or not 0<=p<=1:raise ValueError('probability in [0,1]')
  if p==0:return self.support
  if p==1:return math.inf
  if p in self.cache:return self.cache[p][0]
  z=self.t+ndtri(p)*self.sd;lo=float(z.min());hi=float(z.max())
  def error(x):
   zz=(x-self.t)/self.sd
   return float((1-p)-ndtr(-zz)@self.w) if p>.5 else float(ndtr(zz)@self.w-p)
  if len(self.w)==1:value=lo
  else:
   # Monotone physical-independent bracket; no density-based stopping shortcut.
   xtol=max(np.nextafter(0.,1.),2e-14*(self.sigma if self.domain=='real' else float(self.sd.min())))
   value=brentq(error,lo,hi,xtol=xtol,rtol=4*np.finfo(float).eps,maxiter=150)
  residual=abs(error(value));self.max_CDF_residual=max(self.max_CDF_residual,residual)
  if residual>CONFIG['numerical']['inverse_CDF_atol']:raise ArithmeticError('quantile CDF residual unresolved')
  x=self.to_x(value);target=1e-13*max(1,abs(x))
  dz=target*self.sigma/(1. if self.domain=='real' else math.exp(value))
  dz=max(dz,4*math.ulp(value))
  for _ in range(30):
   # A one-component mathematical bracket has lo=hi, but its float ndtri
   # need not invert rounded ndtr exactly. Expand around the computed root.
   zl,zh=value-dz,value+dz
   if error(zl)<=0<=error(zh):break
   dz*=2
  else:raise ArithmeticError('inverse query has no signed bracket')
  bracket=[self.to_x(zl),self.to_x(zh)]
  if bracket[1]-bracket[0]>CONFIG['numerical']['quantile_bracket_relative']*max(1,abs(x)):
   raise ArithmeticError('inverse query coordinate bracket unresolved despite small CDF residual')
  self.cache[p]=(x,bracket,residual,error(value))
  return x
 def qrange(self,p):
  x=self.q(p)
  return [x,x] if p in (0,1) else self.cache[p][1]
 def H(self,p):
  if p==0 or p==1:return 0.
  x=self.q(float(p));z=self.to_z(x);zz=(z-self.t)/self.sd
  mass=ndtr(zz)
  if self.domain=='real':
   terms=((self.t-self.mu)*mass-self.sd*np.exp(-.5*zz*zz)/math.sqrt(2*math.pi))/self.sigma
  else:
   means=np.exp(self.t+self.v/2)
   difference=-normal_mass(zz-self.sd,zz)
   terms=((means-self.mu)*mass+means*difference)/self.sigma
  return math.fsum(float(a*b) for a,b in zip(self.w,terms))-x*self.cache[p][3]
 def width(self,u,c):
  if c<=0 or c>=1 or u<0 or u+c>1+1e-14:raise ValueError('valid start/content')
  return self.q(min(1.,u+c))-self.q(u)
 def mean(self,u,c):
  return (self.H(min(1.,u+c))-self.H(u))/c
 def density(self,x):
  z=self.to_z(x)
  if not math.isfinite(z):return 0.
  f=np.exp(-.5*((z-self.t)/self.sd)**2)/(self.sd*math.sqrt(2*math.pi))
  if self.domain=='positive':f/=math.exp(z)
  return float(f@self.w)*self.sigma
 def density_bounds(self,lo,hi):
  if lo>hi:raise ValueError('ordered density bracket')
  if not math.isfinite(lo) or not math.isfinite(hi):return 0.,math.inf
  zlo,zhi=self.to_z(lo),self.to_z(hi)
  def component(z):
   out=np.exp(-.5*((z-self.t)/self.sd)**2)/(self.sd*math.sqrt(2*math.pi))
   return out if self.domain=='real' else out/np.exp(z)
  a,b=component(zlo),component(zhi)
  mode=self.t if self.domain=='real' else self.t-self.v
  peak=component(np.maximum(zlo,np.minimum(zhi,mode)))
  return float(np.minimum(a,b)@self.w)*self.sigma,float(peak@self.w)*self.sigma

class Envelope:
 def __init__(self,law,c,eta,residual=None):
  self.law,self.c,self.eta=law,c,eta
  self.r=0 if residual is None else residual['residual']
  self.mu=[0.,0.] if residual is None else residual['standardized_mu']
  self.sd=[1.,1.] if residual is None else residual['relative_sd']
  self.eps=CONFIG['numerical']['inverse_CDF_atol'];self.keep=1-self.r
  if not 0<c<1 or eta<0 or self.keep<=0:raise ValueError('valid c/eta/residual')
 def qbounds(self,p):
  lo=self.law.support;hi=math.inf
  pl=(p-self.r-self.eps)/self.keep;pu=(p+self.eps)/self.keep
  if pl>0:lo=self.law.qrange(min(1.,pl))[0]
  if pu<1:hi=self.law.qrange(max(0.,pu))[1]
  return lo,hi
 def widths(self,u):
  lo1,hi1=self.qbounds(u);lo2,hi2=self.qbounds(u+self.c)
  return max(0.,lo2-hi1),hi2-lo1
 def means(self,u):
  p0,p1=u,u+self.c;l0=(p0-self.r-self.eps)/self.keep;l1=(p1-self.r-self.eps)/self.keep
  if l0<0:
   if not math.isfinite(self.law.support):lower=-math.inf
   else:lower=((min(p1,self.r+self.eps)-p0)*self.law.support+self.keep*self.law.H(max(0.,l1)))/self.c
  else:lower=self.keep*(self.law.H(l1)-self.law.H(l0))/self.c
  h0=(p0+self.eps)/self.keep;h1=(p1+self.eps)/self.keep
  upper=math.inf if h1>=1 else self.keep*(self.law.H(h1)-self.law.H(h0))/self.c
  return lower-1e-11,upper+1e-11
 def displacement(self,u):
  a,b=self.means(u)
  if self.sd[0]<=0:return [-math.inf,math.inf]
  return divide_interval([a-self.mu[1],b-self.mu[0]],self.sd)
 def feasible_sets(self):
  end=1-self.c
  def root(f):
   a,b=f(0.),f(end)
   if a>=0:return 0.
   if b<=0:return end
   return float(brentq(f,0.,end,xtol=2e-14,rtol=2e-14))
  if self.eta==0:return dict(outer=[root(lambda x:self.displacement(x)[1]),root(lambda x:self.displacement(x)[0])],inner=None,reason='Equality requires separate continuity/root enclosure')
  margin=CONFIG['numerical']['feasible_margin']
  outer=[root(lambda x:self.displacement(x)[1]+self.eta),root(lambda x:self.displacement(x)[0]-self.eta)]
  inner=[root(lambda x:self.displacement(x)[0]+self.eta-margin),root(lambda x:self.displacement(x)[1]-self.eta+margin)]
  if inner[0]>inner[1] or any(abs(v)>self.eta-margin/2 for v in self.displacement(sum(inner)/2)):inner=None
  return dict(outer=outer,inner=inner)
 def lower_cell(self,a,b):
  """Lower envelope is a FINITE-prefix quantile width with adjusted content.

  Its derivative is bounded; no assertion about unknown residual density.
  """
  elementary=max(0.,self.qbounds(a+self.c)[0]-self.qbounds(b)[1])
  ca=(self.c-self.r-2*self.eps)/self.keep
  x=(a+self.eps)/self.keep;y=(b+self.eps)/self.keep
  if ca<=0 or x<=0 or y+ca>=1:return elementary
  qa,qb=self.law.qrange(x)[0],self.law.qrange(y)[1]
  ra,rb=self.law.qrange(x+ca)[0],self.law.qrange(y+ca)[1]
  fl,fu=self.law.density_bounds(qa,qb);gl,gu=self.law.density_bounds(ra,rb)
  if min(fl,gl)<=0 or not math.isfinite(max(fu,gu)):return elementary
  dl=(1/gu-1/fl)/self.keep;du=(1/gl-1/fu)/self.keep
  wa=self.law.qrange(x+ca)[0]-self.law.qrange(x)[1]
  wb=self.law.qrange(y+ca)[0]-self.law.qrange(y)[1];length=b-a
  # Minimum of two affine lower supports over the whole cell.
  candidates=[0.,length]
  if dl!=du:
   cross=(wb-du*length-wa)/(dl-du)
   if 0<cross<length:candidates.append(cross)
  improved=min(max(wa+dl*t,wb-du*(length-t)) for t in candidates)
  return max(elementary,improved-2e-11,0.)
