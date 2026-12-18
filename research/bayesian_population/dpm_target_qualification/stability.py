"""Deterministic transport and perturbation utilities, never posterior claims."""
import math
from fractions import Fraction as F
import numpy as np

def rational(x):
 return x if isinstance(x,F) else F.from_float(x) if isinstance(x,float) else F(x)
def _law(x,w):
 if len(x)!=len(w) or not len(x):raise ValueError('nonempty equal-length law arrays')
 d={}
 for a,b in zip(x,w):
  if not np.isfinite([float(a),float(b)]).all() or b<0:raise ValueError('finite support/nonnegative weights')
  a,b=rational(a),rational(b)
  if b:d[a]=d.get(a,F(0))+b
 total=sum(d.values())
 if total<=0:raise ValueError('positive total mass')
 return [(a,b/total) for a,b in sorted(d.items())]
def w2_squared(x,w,y,v):
 """Exact rational quantile-coupling cost for stored finite laws."""
 a=_law(x,w);b=_law(y,v);i=j=0;ra=a[0][1];rb=b[0][1];cost=F(0)
 while i<len(a) and j<len(b):
  mass=min(ra,rb);cost+=mass*(a[i][0]-b[j][0])**2;ra-=mass;rb-=mass
  if ra==0:
   i+=1
   if i<len(a):ra=a[i][1]
  if rb==0:
   j+=1
   if j<len(b):rb=b[j][1]
 return cost
def window_mean(x,w,u,c):
 u,c=rational(u),rational(c)
 if not 0<c<1 or u<0 or u+c>1:raise ValueError('fractional window in[0,1]')
 start=F(0);moment=F(0)
 for a,b in _law(x,w):
  stop=start+b;mass=max(F(0),min(stop,u+c)-max(start,u));moment+=mass*a;start=stop
 return moment/c
def displacement_bound(w2,c,sigma_f,sigma_g):
 if not np.isfinite([w2,c,sigma_f,sigma_g]).all() or w2<0 or not 0<c<1 or min(sigma_f,sigma_g)<=0:raise ValueError('finite valid W2,c and positive SDs')
 return 2*math.sqrt((1-c)/c)*w2/max(sigma_f,sigma_g)
def location_bound(width_error,feasible_distance,width_modulus,growth,exponent,separation,solver_gap=0):
 vals=[width_error,feasible_distance,width_modulus,growth,exponent,separation,solver_gap]
 if not np.isfinite(vals).all() or min(width_error,feasible_distance,width_modulus,solver_gap)<0 or min(growth,exponent)<=0:raise ValueError('nonnegative errors and positive verified growth/exponent')
 gap=2*(width_error+width_modulus)+solver_gap
 if separation<=gap:return dict(status='UNRESOLVED',objective_gap=gap,radius=None)
 return dict(status='CONDITIONAL_BOUND',objective_gap=gap,radius=feasible_distance+(gap/growth)**(1/exponent),assumption='Inputs are verified uniform objective error, Hausdorff feasible distance, width modulus, growth and global separation; this function does not verify them.')
