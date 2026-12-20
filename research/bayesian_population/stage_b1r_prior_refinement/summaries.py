"""Pointwise retrospective uncertainty; never discard numerical failures."""
import csv,json,math,time
from pathlib import Path
from collections import defaultdict
import numpy as np
from .common import OUT,ROOT,SOURCE,CONFIG,write,sha,git
from .analysis import serializable
from .conditional_mc import scaled_CDF
from ..stage_b1_prior_qualification.prior import specification
from ..stage_b1_prior_qualification.summaries import event_interval,quantile_interval

def binary(lower,upper,exception=0.):
 if any(x not in [0,1] for x in list(lower)+list(upper)):raise ValueError('binomial limits require genuine binary indicators')
 r=event_interval(lower,upper,.05,exception)
 r['precision_met']=(r['upper']-r['lower'])/2<=.05
 r['scope']='Pointwise 95% retrospective interval, conditional numerical inputs; all registered IDs retained'
 return r

def fractional(lower,upper,exception=0.):
 lo,hi=np.asarray(lower,float),np.asarray(upper,float)
 if not len(lo) or lo.shape!=hi.shape or np.any(lo<0) or np.any(hi>1) or np.any(lo>hi) or not np.isfinite(lo).all() or not np.isfinite(hi).all():raise ValueError('bounded ordered probabilities')
 radius=math.sqrt(math.log(2/.05)/(2*len(lo)))
 a=max(0,float(lo.mean())-radius-exception);b=min(1,float(hi.mean())+radius+exception)
 return dict(N=len(lo),lower=a,upper=b,mean_enclosure=[float(lo.mean()),float(hi.mean())],Hoeffding_radius=radius,residual_exception=exception,
  confidence=.95,precision_met=(b-a)/2<=.05,method='Hoeffding bounded fractional estimates, NOT binomial counts',numerical_ambiguous=int(np.sum(hi-lo>1e-8)))

def qsummary(rows,point,bounds,dimensionless=False,exception=0.):
 n=len(rows);ps=[];ls=[];us=[];available=0
 for r in rows:
  try:
   v=point(r);a,b=bounds(r)
   if v is None or a is None or b is None or not math.isfinite(v) or math.isnan(a) or math.isnan(b) or a>b:raise ValueError
   available+=1;ps.append(v);ls.append(a);us.append(b)
  except (KeyError,ValueError,TypeError,ZeroDivisionError):ls.append(-math.inf);us.append(math.inf)
 qs=[]
 for q in CONFIG['summaries']['outer_quantiles']:
  row=quantile_interval(ls,us,q,.05,exception);width=None if row['lower'] is None or row['upper'] is None else row['upper']-row['lower']
  criterion=.05 if .25<=q<=.75 else .2
  row.update(registered_dimensionless_precision=criterion if dimensionless else None,precision_met=bool(dimensionless and width is not None and width<=criterion),
   status='PASS' if dimensionless and width is not None and width<=criterion else 'UNRESOLVED' if dimensionless else 'DESCRIPTIVE',point=float(np.quantile(ps,q)) if available==n else None)
  qs.append(row)
 return dict(N_registered=n,N_point_available=available,N_unresolved=n-available,point_quantiles={str(q):float(np.quantile(ps,q)) for q in CONFIG['summaries']['outer_quantiles']} if available==n else {},quantiles=qs,
  note='Exact-rank intervals with numerical enclosures; point summaries require every population, no successful-only estimate')

def main():
 cp=json.loads((OUT/'CHEAP_COMPLETE.json').read_text());p=Path(cp['path'])/'records.jsonl';assert sha(p)==cp['records_sha256']
 cheap=[json.loads(x) for x in p.read_text().splitlines()];assert len(cheap)==6144 and len({tuple(r['id']) for r in cheap})==6144
 oracle=json.loads((OUT/'ORACLES.json').read_text());oracle_map={(r['domain'],r['prior'],r['order']):r for r in oracle['rows']}
 groups=defaultdict(list)
 for r in cheap:
  groups[tuple(r['id'][:3])].append(r)
  groups[(r['id'][0],r['id'][1],'pooled')].append(r)
 rows=[];delta=CONFIG['residual_risk']['cheap_family']/6144
 for key,data in sorted(groups.items(),key=lambda x:str(x[0])):
  domain,name,bank=key;n=len(data);valid=[r for r in data if r['status']=='L1_CONDITIONAL_NUMERICS']
  base=dict(domain=domain,prior=name,bank=bank,N_registered=n,N_numerically_available=len(valid),
   pooled_scope='Two independently seeded, identically generated deterministic-K32 banks' if bank=='pooled' else 'single independent bank')
  moments=[]
  for order in [1,2,4]:
   exact=oracle_map[domain,name,order]
   if len(valid)!=n:
    moments.append(dict(order=order,status='UNRESOLVED',N_registered=n,N_available=len(valid),analytic=exact));continue
   ss=math.fsum(r['weights_sum_squares'] for r in valid)
   rawvar=(exact['raw_shape_variance_coefficient']*ss+exact['raw_global_variance_coefficient']*n)/(n*n)
   cmvar=exact['CM_shape_variance_coefficient']*ss/(n*n)
   raw=float(np.mean([r['raw_fixed32_moments'][str(order)] for r in valid]))
   cm=float(np.mean([r['CM_fixed32_moments'][str(order)] for r in valid]))
   centered=float(np.mean([r['centered_moments'][str(order)] for r in valid]))
   rr=math.sqrt(rawvar/.05);cr=math.sqrt(cmvar/.05)
   moments.append(dict(order=order,status='ANALYTIC_TARGET_PASS; MC precision separately reported',N=n,
    analytic_mean=exact['mean'],historical_raw_fourth_mean=float(np.mean([r['historical_raw_fourth'] for r in valid])) if order==4 else None,
    raw_fixed32_mean=raw,CM_fixed32_mean=cm,centered_fixed32_mean=centered,raw_conditional_variance_of_mean=rawvar,CM_conditional_variance_of_mean=cmvar,
    raw_Chebyshev_95=[raw-rr,raw+rr],CM_Chebyshev_95=[cm-cr,cm+cr],raw_MCSE=math.sqrt(rawvar),CM_MCSE=math.sqrt(cmvar),
    exact_infinite_population_variance=exact['raw_population_moment_variance'],exact_infinite_CM_variance=exact['CM_population_variance'],
    scope='Conditional on all deterministic-prefix weights; iid centered atoms/shared-g structure. Analytical variances, not bootstrap or empirical CLT.'))
  base['moments']=moments
  base['shape']={}
  for target,point,bounds,dim in [
   ('centered_mean',lambda r:r['centered_mean'],lambda r:r['residual_enclosure']['mu'],False),
   ('centered_sd',lambda r:r['centered_sd'],lambda r:r['residual_enclosure']['sd'],False),
   ('IQR_sigma',lambda r:r['IQR_sigma'],lambda r:r['IQR_sigma_bounds'],True),
   ('asymmetry',lambda r:r['quantile_asymmetry'],lambda r:r['asymmetry_bounds'],True)]:
   base['shape'][target]=qsummary(data,point,bounds,dim,delta)
  if domain=='positive':base['shape']['CV_offset']=qsummary(data,lambda r:r['positive_CV'],lambda r:r['CV_bounds'],True,delta)
  for tailname in (['right_exp4'] if domain=='positive' else ['left_4','right_4']):
   for quantity in ['probability','absolute_first_share','raw_second_share','centered_variance_share']:
    def trow(r,name=tailname):return next(t for t in r['centered_tails'] if t['point']['name']==name)
    base['shape'][tailname+':'+quantity]=qsummary(data,lambda r,k=quantity:trow(r)['point'][k],lambda r,k=quantity:trow(r)['intervals'][k],True,delta)
  lower=[];upper=[];cmlo=[];cmhi=[];meanlo=[];meanhi=[];rawlo=[];rawhi=[]
  sdlo=[];sdhi=[]
  for r in data:
   if r['status']!='L1_CONDITIONAL_NUMERICS':
    lower.append(0);upper.append(1);cmlo.append(0);cmhi.append(1);meanlo.append(0);meanhi.append(1);rawlo.append(0);rawhi.append(1);sdlo.append(0);sdhi.append(1);continue
   lower.append(r['fixed_action']['definite']);upper.append(r['fixed_action']['possible'])
   a,b=r['conditional_fixed_tail_event'];cmlo.append(a);cmhi.append(b)
   a,b=r['conditional_mean_event'];meanlo.append(a);meanhi.append(b)
   q=r['quantile_enclosures_prefix_units']['0.99'];mu=r['centered_mean'];sd=r['centered_sd'];ql,qh=[mu+sd*x for x in q]
   threshold=4-r['g'] if domain=='real' else math.exp(4-r['g'])
   rawlo.append(int(ql>threshold));rawhi.append(int(qh>threshold))
   a,b=r['residual_enclosure']['sd'] if domain=='real' else r['CV_bounds']
   sdlo.append(int(a>1));sdhi.append(int(b>1))
  base['events']=dict(fixed_action_joint=binary(lower,upper,delta),
   fixed_tail_mass_above_point01_raw_g=binary(rawlo,rawhi),
   fixed_tail_mass_above_point01_integrated_g=fractional(cmlo,cmhi),
   population_mean_above2_integrated_g=fractional(meanlo,meanhi,delta),
   centered_SD_above1=binary(sdlo,sdhi,delta) if domain=='real' else None,
   positive_CV_above1=binary(sdlo,sdhi,delta) if domain=='positive' else None)
  rows.append(base)
 sp=json.loads((OUT/'SOLVE_COMPLETE.json').read_text());solvepath=Path(sp['path'])
 cases={tuple(r['id']):r for r in [json.loads(p.read_text()) for p in solvepath.glob('case-*.json')]}
 functionals=[]
 for domain in ['real','positive']:
  for name in ['analytical-A','original','fixed']:
   for bank in [0,1,'pooled']:
    expected=[tuple(r['id']) for r in CONFIG['functional_panel'] if r['id'][:2]==[domain,name] and (bank=='pooled' or r['id'][2]==bank)]
    data=[cases.get(i,dict(id=list(i),status='NOT RUN')) for i in expected];n=len(data)
    vals={}
    for target in ['width_sigma','price_sigma']:
     def bnd(r,k=target):return r.get(k) if r['status']=='L1_VALUE' else [0,math.inf]
     vals[target]=qsummary(data,lambda r,k=target:sum(r[k])/2 if r['status']=='L1_VALUE' else None,bnd,True,.01/321)
    wd=[];wu=[];pd=[];pu=[]
    for r in data:
     wb=r.get('width_sigma',[0,math.inf]) if r['status']=='L1_VALUE' else [0,math.inf]
     pb=r.get('price_sigma',[0,math.inf]) if r['status']=='L1_VALUE' else [0,math.inf]
     wd.append(int(wb[0]>3));wu.append(int(wb[1]>3));pd.append(int(pb[0]>.1));pu.append(int(pb[1]>.1))
    cdfs={}
    prior=specification(name,domain)
    for t in [1,2,4,8]:
     low=[];high=[]
     for r in data:
      if r['status']!='L1_VALUE':low.append(0.);high.append(1.);continue
      lb,ub=r['constrained']['conditional_bounds'];scale=r['finite_prefix_units']['sd']
      if domain=='positive':a,b=scaled_CDF(t,[scale*lb,scale*ub],prior)
      else:a,b=float(scale*ub<=t),float(scale*lb<=t)
      low.append(a);high.append(b)
     cdfs[str(t)]=fractional(low,high,.01/321)
    functionals.append(dict(domain=domain,prior=name,bank=bank,N_requested=n,N_attempted=sum(r['status']!='NOT RUN' for r in data),
     N_L1=sum(r['status']=='L1_VALUE' for r in data),N_unresolved=sum(r['status'] not in ['L1_VALUE','NOT RUN'] for r in data),
     summaries=vals,normalized_width_above3=binary(wd,wu,.01/321),normalized_price_above_point1=binary(pd,pu,.01/321),
     positive_global_scale_integrated_width_CDF=cdfs if domain=='positive' else None,real_translation_invariant_width_CDF=cdfs if domain=='real' else None,
     endpoint_contact_status='UNRESOLVED; near-optimal set covers separate from value qualification'))
 destination=OUT/'summary'/str(time.time_ns());destination.mkdir(parents=True)
 write(destination/'cheap-banks.json',serializable(rows));write(destination/'functional-banks.json',serializable(functionals))
 flat=[]
 for r in cheap:
  flat.append(dict(id='/'.join(map(str,r['id'])),status=r['status'],g=r.get('g'),residual=r.get('residual'),original_K=r.get('original_K'),
   raw4=r.get('raw_fixed32_moments',{}).get('4'),CM4=r.get('CM_fixed32_moments',{}).get('4'),centered4=r.get('centered_moments',{}).get('4'),
   sd=r.get('centered_sd'),CV=r.get('positive_CV'),IQR_sigma=r.get('IQR_sigma'),asymmetry=r.get('quantile_asymmetry')))
 with (destination/'paired-populations.csv').open('x',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(flat[0]),lineterminator='\n');w.writeheader();w.writerows(flat)
 receipt=dict(status='COMPLETE',path=str(destination),N_prior_reused=6144,N_new_independent=0,cheap_banks=18,functional_groups=len(functionals),
  cheap_banks_sha256=sha(destination/'cheap-banks.json'),functional_banks_sha256=sha(destination/'functional-banks.json'),paired_csv_sha256=sha(destination/'paired-populations.csv'),
  pointwise_confidence=.95,retrospective=True,N_analytic_rows=len(oracle['rows']),source_commit=git('rev-parse','HEAD'))
 write(destination/'receipt.json',receipt);write('SUMMARY.json',receipt);print(json.dumps(receipt),flush=True)
