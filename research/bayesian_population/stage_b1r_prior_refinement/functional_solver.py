"""Bounded conditional-floating global values, feasible witnesses and near sets."""
import heapq,math,time
import numpy as np
from scipy.optimize import minimize_scalar
from .common import CONFIG
from .numerical_enclosures import Law,Envelope,divide_interval

def optimize(env,tolerance=.0004,max_cells=None,max_CPU=None):
 start=time.process_time()
 max_cells=CONFIG['numerical']['max_cells'] if max_cells is None else max_cells
 max_CPU=CONFIG['numerical']['max_CPU_per_case'] if max_CPU is None else max_CPU
 sets=env.feasible_sets() if math.isfinite(env.eta) else dict(outer=[0.,1-env.c],inner=[0.,1-env.c])
 outer,inner=sets['outer'],sets['inner']
 if inner is None:return dict(status='UNRESOLVED',reason='No strict inner feasible witness; equality needs separate root argument',sets=sets,CPU_seconds=time.process_time()-start)
 left,right=inner
 best=math.inf;pick=None
 def incumbent(u):
  nonlocal best,pick
  if not left<=u<=right:return
  if math.isfinite(env.eta) and any(abs(x)>env.eta-CONFIG['numerical']['feasible_margin']/2 for x in env.displacement(u)):return
  width=env.widths(u)[1]
  if width<best and math.isfinite(width):best,pick=width,u
 grid=np.linspace(left,right,17);values=[]
 for u in grid:
  u=float(u);incumbent(u);values.append(env.widths(u)[1])
 for j in range(1,16):
  if values[j]<=min(values[j-1],values[j+1]):
   fit=minimize_scalar(lambda u:env.widths(float(u))[1],bounds=(float(grid[j-1]),float(grid[j+1])),method='bounded',options={'xatol':1e-12})
   if fit.success:incumbent(float(fit.x))
 if not math.isfinite(best):return dict(status='UNRESOLVED',reason='No finite feasible incumbent',sets=sets,CPU_seconds=time.process_time()-start)
 heap=[];terminal=[];counter=0
 def cell(a,b):
  nonlocal counter
  lower=env.lower_cell(a,b);counter+=1
  heapq.heappush(heap,(lower,counter,a,b))
 cell(*outer);reason='value gap';steps=0
 while heap:
  lower,_,a,b=heap[0]
  if best-lower<=tolerance:break
  if time.process_time()-start>max_CPU:reason='per-case CPU ceiling';break
  if steps>=max_cells:reason='cell ceiling';break
  heapq.heappop(heap)
  if lower>best:terminal.append((lower,a,b));continue
  mid=(a+b)/2
  if mid==a or mid==b:terminal.append((lower,a,b));reason='binary64 cell exhaustion';break
  incumbent(min(right,max(left,mid)))
  cell(a,mid);cell(mid,b);steps+=1
 allcells=terminal+[(v,a,b) for v,_,a,b in heap]
 lower=min([best]+[x[0] for x in allcells])
 if lower>best+1e-10:raise ArithmeticError('global lower bound exceeds feasible upper witness')
 near=[(a,b) for value,a,b in allcells if value<=best+CONFIG['numerical']['near_optimal_gap_sigma']]
 near.sort();merged=[]
 for a,b in near:
  if merged and a<=merged[-1][1]+1e-14:merged[-1][1]=max(merged[-1][1],b)
  else:merged.append([a,b])
 witness=dict(u=pick,prefix_lower=env.law.q(pick),prefix_upper=env.law.q(pick+env.c),prefix_width=env.law.width(pick,env.c),
  prefix_displacement=env.law.mean(pick,env.c),full_displacement_enclosure=env.displacement(pick),
  full_window_exists_at_same_start=True,endpoints='prefix representative only; quantile envelopes represent full unknown endpoints')
 return dict(status='L1_VALUE' if best-lower<=tolerance else 'UNRESOLVED',conditional_bounds=[max(0.,lower),best],
  gap=best-lower,reason=reason,witness=witness,sets=sets,near_optimal_start_cover=merged,
  cells_subdivided=steps,cells_remaining=len(heap),CPU_seconds=time.process_time()-start,
  interpretation='Global lower envelope and feasible exact-content witness, conditional on floating kernel/quantile/moment inputs and declared residual event. L2 unavailable.')

def solve(d,residual=None,c=.9,eta=.1,max_CPU=None):
 law=Law(d);free=Envelope(law,c,math.inf,residual);con=Envelope(law,c,eta,residual)
 if eta==0:
  outer=con.feasible_sets()['outer']
  return dict(status='UNRESOLVED_EQUALITY',eta=0,root_start_enclosure=outer,
   reason='No positive allowance substituted; exact equality requires separate continuity/numerical root enclosure',L2=False)
 sdlo=con.sd[0]
 if sdlo<=0:return dict(status='UNRESOLVED',reason='full SD lower bound nonpositive',L2=False)
 budget=CONFIG['numerical']['max_CPU_per_case'] if max_CPU is None else max_CPU
 start=time.process_time()
 a=optimize(free,.0004*sdlo,max_CPU=budget/2)
 remaining=max(.01,budget-(time.process_time()-start))
 b=optimize(con,.0004*sdlo,max_CPU=remaining)
 result=dict(level='L1 conditional numerical checks',free=a,constrained=b,L2=False,CPU_seconds=time.process_time()-start,max_CDF_residual=law.max_CDF_residual)
 if 'conditional_bounds' not in a or 'conditional_bounds' not in b:
  result.update(status='UNRESOLVED',reason='value/feasibility bound unavailable');return result
 lf,uf=a['conditional_bounds'];lc,uc=b['conditional_bounds']
 if uc<lf-1e-10:raise ArithmeticError('inconsistent paired values')
 price=[max(0.,lc-uf),max(0.,uc-lf)]
 wn=divide_interval([lc,uc],con.sd);pn=divide_interval(price,con.sd)
 wp=wn[1]-wn[0]<=CONFIG['numerical']['normalized_width_gap']
 pp=pn[1]-pn[0]<=CONFIG['numerical']['normalized_price_gap']
 result.update(status='L1_VALUE' if wp and pp else 'UNRESOLVED',width_sigma=wn,price_sigma=pn,
  width_criterion=wp,price_criterion=pp,paired_price_bounds=price,
  optimizer_status='SET_COVER_ONLY; no isolation/growth assumption',contact_status='AMBIGUOUS at numerical resolution; no exact-zero claim',
  finite_prefix_units=dict(mean=law.mu,sd=law.sigma),full_relative_sd=con.sd)
 return result
