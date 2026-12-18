"""Global cell bounds with explicit floating-input and residual limitations."""
import math
import numpy as np
from scipy.optimize import brentq,minimize_scalar
from .common import CONFIG
from .population import quantile_sandwich

def integrated_quantile(d,p):
 if p==0:return 0.
 if p==1:return d.mu
 return float(d.partial_moment(float(d.quantile(p)),1))

def window(d,u,c):
 if not 0<c<1 or not 0<=u<=1-c+1e-14:raise ValueError('valid content/start')
 u=min(u,1-c)
 lo,hi=map(float,d.quantile([u,u+c]));mean=(integrated_quantile(d,u+c)-integrated_quantile(d,u))/c
 return dict(lower=lo,upper=hi,width=hi-lo,mean=mean,d=(mean-d.mu)/d.sigma)

def reject_certificate(numerical_inputs_certified=False):
 if not numerical_inputs_certified:raise ValueError('VERIFIED_ENCLOSURE requires independently valid outward numerical enclosures; point queries insufficient')

def global_cell_lower(q_ac_lower,q_b_upper):
 if not np.isfinite([q_ac_lower,q_b_upper]).all():return 0.
 return max(0.,q_ac_lower-q_b_upper)

def paired_price(constrained,free):
 lc,uc=constrained;lf,uf=free
 if min(lc,lf)<0 or lc>uc or lf>uf or uc<lf:raise ArithmeticError('inconsistent paired global value bounds; no silent price clipping')
 return [max(0.,lc-uf),uc-lf]

def evaluate(d,residual_bounds,c=.9,eta=.1,grids=None):
 if not 0<c<1 or not math.isfinite(eta) or eta<=0 or d.sigma<=0:raise ValueError('positive allowance/content/SD; eta=0 only separate fixtures')
 grids=CONFIG['functional_grids'] if grids is None else grids
 if any(not isinstance(k,int) or k<3 for k in grids):raise ValueError('finite registered grids')
 r=residual_bounds['residual_mass'];e=math.sqrt(residual_bounds['w2_squared_upper'])
 dbound=2*math.sqrt((1-c)/c)*e/d.sigma
 cache={}
 qcache={}
 def qbound(p):
  p=float(p)
  if p not in qcache:qcache[p]=quantile_sandwich(d,r,p)
  return qcache[p]
 def node(u):
  u=float(u)
  if u not in cache:cache[u]=window(d,u,c)
  return cache[u]
 # Strictly monotone fractional mean, not unimodal objective.
 def displacement(u):return node(u)['d']
 dlo,dhi=displacement(0),displacement(1-c)
 feasible=[0.,1-c]
 if dlo < -eta:feasible[0]=brentq(lambda u:displacement(u)+eta,0,1-c,xtol=1e-14)
 if dhi > eta:feasible[1]=brentq(lambda u:displacement(u)-eta,0,1-c,xtol=1e-14)
 if feasible[0]>feasible[1]:raise ArithmeticError('empty approximate feasible set')
 history=[];best=None
 for size in grids:
  u=np.linspace(0,1-c,size)
  # Batched inversion reuses the unchanged mixture implementation.
  probs=np.r_[u,u+c];q=d.quantile(probs)
  integrals=np.asarray(d.partial_moment(q,1),float)
  integrals[probs==0]=0.;integrals[probs==1]=d.mu
  means=(integrals[size:]-integrals[:size])/c
  lower_probs=(probs-r)/(1-r);upper_probs=probs/(1-r)
  lower=np.full(len(probs),d.offset if d.domain=='positive' else -math.inf)
  upper=np.full(len(probs),math.inf)
  valid=(probs>r)&(probs<1);lower[valid]=d.quantile(lower_probs[valid])
  valid=(probs<1-r)&(probs>0);upper[valid]=d.quantile(upper_probs[valid])
  lower[probs==1]=math.inf;upper[probs==0]=d.offset if d.domain=='positive' else -math.inf
  for p,low,hi in zip(probs,lower,upper):qcache[float(p)]=(float(low),float(hi))
  for j,x in enumerate(u):
   cache[float(x)]=dict(lower=float(q[j]),upper=float(q[j+size]),width=float(q[j+size]-q[j]),mean=float(means[j]),d=float((means[j]-d.mu)/d.sigma))
  candidates=[float(x) for x in u if math.isfinite(node(float(x))['width'])]
  # Refine every grid-local candidate, avoiding a global-unimodality assumption.
  for j in range(1,size-1):
   if node(float(u[j]))['width']<=node(float(u[j-1]))['width'] and node(float(u[j]))['width']<=node(float(u[j+1]))['width']:
    opt=minimize_scalar(lambda x:node(float(x))['width'],bounds=(float(u[j-1]),float(u[j+1])),method='bounded',options={'xatol':1e-12})
    if opt.success:candidates.append(float(opt.x))
  candidates+=feasible
  if dlo<0<dhi:candidates.append(float(brentq(displacement,0,1-c,xtol=1e-14)))
  # A conservative margin covers residual displacement, not numerical outward rounding.
  if dlo < -max(0,eta-dbound) and eta>dbound:
   candidates.append(float(brentq(lambda x:displacement(x)+eta-dbound,0,1-c,xtol=1e-14)))
  if dhi > max(0,eta-dbound) and eta>dbound:
   candidates.append(float(brentq(lambda x:displacement(x)-eta+dbound,0,1-c,xtol=1e-14)))
  upper_free=upper_con=math.inf;pick_free=pick_con=None
  for x in candidates:
   n=node(x);lo=qbound(x)[0];hi=qbound(x+c)[1]
   width=hi-lo
   if math.isfinite(width) and width<upper_free:upper_free=width;pick_free=x
   if math.isfinite(width) and abs(n['d'])+dbound<=eta and width<upper_con:upper_con=width;pick_con=x
  lower_free=lower_con=math.inf
  for left,right in zip(u[:-1],u[1:]):
   lower=global_cell_lower(qbound(float(left+c))[0],qbound(float(right))[1])
   lower_free=min(lower_free,lower)
   if not (node(float(left))['d']-dbound>eta or node(float(right))['d']+dbound < -eta):lower_con=min(lower_con,lower)
  if not math.isfinite(upper_con):
   history.append(dict(grid=size,status='UNRESOLVED',reason='No strict residual-feasible finite incumbent; no arbitrary tolerance widening'));continue
  bounds_c=[lower_con,upper_con];bounds_f=[lower_free,upper_free]
  price=paired_price(bounds_c,bounds_f)
  good=(upper_con-lower_con<=CONFIG['functional_value_tolerance_sigma']*d.sigma and upper_free-lower_free<=CONFIG['functional_value_tolerance_sigma']*d.sigma)
  rec=dict(grid=size,status='REFINED_APPROXIMATION',width_precision_met=good,constrained_bounds=bounds_c,free_bounds=bounds_f,paired_price_bounds=price,
   constrained_width=node(pick_con)['width'],free_width=node(pick_free)['width'],paired_price=node(pick_con)['width']-node(pick_free)['width'],
   width_over_sigma=node(pick_con)['width']/d.sigma,price_over_sigma=(node(pick_con)['width']-node(pick_free)['width'])/d.sigma,
   representative_constrained=node(pick_con),representative_free=node(pick_free),feasible_start_approximation=feasible,
   residual_displacement_bound=dbound,endpoint_status='REPRESENTATIVE_ONLY: no isolation/growth certificate',
   contact_status='AMBIGUOUS: not an exact zero-price event certificate',
   enclosure_status='CONDITIONAL_ANALYTIC_BOUND_FLOAT_INPUTS',formal_certification=False)
  if rec['paired_price'] < -1e-10*d.sigma:raise ArithmeticError('negative candidate price; retain unresolved result')
  history.append({k:v for k,v in rec.items() if k not in ['representative_constrained','representative_free']});best=rec
  if good:break
 if best is None:return dict(status='UNRESOLVED',history=history,reason='No qualified candidate width',formal_certification=False)
 best['history']=history
 best['numeric_limitation']='Global monotone-cell lower bound and residual algebra are conditional on point kernel/quantile accuracy, not formal outward certification. Grid/candidate agreement does not certify endpoints.'
 return best
