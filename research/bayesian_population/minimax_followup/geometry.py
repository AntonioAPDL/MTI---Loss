"""Prospective enclosure accounting; no optimizer residual is an event draw.

Inputs must be genuine numerical enclosures if certification is intended.
Existing MTI floating objective gaps are not interval-arithmetic certificates.
"""
import math
import numpy as np

def price_bounds(constrained,free):
 l,u=constrained;a,b=free
 if not np.isfinite([l,u,a,b]).all() or l>u or a>b:raise ValueError('ordered finite enclosures required')
 if u<a:raise ArithmeticError('constrained optimum below free optimum: invalid enclosures')
 return max(0.,l-b),max(0.,u-a)
def price_event(bounds,shared_feasible_minimizer=False):
 l,u=bounds
 if l<0 or u<l:raise ValueError('nonnegative ordered price enclosure required')
 if shared_feasible_minimizer:
  if l>0:raise ValueError('contradictory zero-price witness')
  return 'zero'
 if l>0:return 'positive'
 return 'unresolved' # A small number is not proof of an atom at zero.
def active_events(displacement,eta,lower_witness=False,upper_witness=False):
 l,u=displacement
 if eta<0 or not np.isfinite([l,u,eta]).all() or l>u:raise ValueError('finite ordered displacement enclosure and eta>=0')
 if lower_witness and not l<=-eta<=u or upper_witness and not l<=eta<=u:raise ValueError('witness outside enclosure')
 return dict(lower=1 if lower_witness else 0 if l>-eta or u<-eta else None,upper=1 if upper_witness else 0 if u<eta or l>eta else None,interior=1 if l>-eta and u<eta else 0 if lower_witness or upper_witness else None)
def location_radius(gap,growth,exponent=2,outside_separation=None):
 if gap<0 or growth<=0 or exponent<=0:raise ValueError('nonnegative gap and positive verified growth/exponent')
 if outside_separation is None or outside_separation<=gap:return None
 return (gap/growth)**(1/exponent)
def probability_enclosure(lower,upper):
 l,u=np.asarray(lower,float),np.asarray(upper,float)
 if l.shape!=u.shape or not l.size or not np.isfinite([l,u]).all() or (l<0).any() or (u>1).any() or (l>u).any():raise ValueError('ordered bounded per-draw enclosures')
 return float(l.mean()),float(u.mean())
