"""Target-level uncertainty for fixed independent outer banks, never fitted chains."""
import csv,json,math,time,hashlib
from pathlib import Path
import numpy as np
from .common import OUT,ROOT,SOURCE,CONFIG,write,sha
from .prior import specification,population_identities
from .summaries import quantile_interval
from .study import record_path,functional_ids

def bounded_ratio(lower,upper,point):
 # A failed numerical ratio is replaced by the entire known support, never
 # silently clipped into an apparently precise interval. Point evidence stays.
 return ([lower,upper],point) if 0<=lower<=upper<=1 and 0<=point<=1 else ([0.,1.],point)

def interval_row(r,target):
 if r['status']=='FAILED':return [-math.inf,math.inf],None
 raw=r['prefix_raw'];b=r['residual_bounds'];keep=1-r['residual'];a=b['omitted_abs_moments_upper']
 if target=='mean':return b['mean_interval'],raw['mean']
 if target=='sd':return b['sd_interval'],raw['sd']
 if target=='variance':return b['variance_interval'],raw['variance']
 if target=='CV':return r.get('CV_interval') or [0,math.inf],raw.get('CV')
 if target in ['raw2','raw4']:
  k=target[-1];return ([keep*raw['raw'][k],keep*raw['raw'][k]+a[k]],raw['raw'][k])
 if target=='mean_squared':
  m=b['mean_interval'];sq=[0 if m[0]<=0<=m[1] else min(x*x for x in m),max(x*x for x in m)]
  return sq,raw['mean']**2
 if target=='within':return [keep*raw['within_variance'],keep*raw['within_variance']+a['2']],raw['within_variance']
 if target=='between':
  w=interval_row(r,'within')[0];v=b['variance_interval']
  return [max(0,v[0]-w[1]),max(0,v[1]-w[0])],raw['between_variance']
 if target.startswith('Q:'):
  q=r.get('reviewed_quantiles',{}).get(target[2:])
  if q is None or q.get('status')!='REFINED_APPROXIMATION':return [-math.inf,math.inf],r.get('quantiles',{}).get(target[2:],{}).get('point')
  return [q['lower'],q['upper']],q['point']
 if target in ['W_sigma','P_sigma','W_raw','P_raw']:
  f=r.get('functionals',{});s=b['sd_interval']
  if f.get('status')!='REFINED_APPROXIMATION' or s[0]<=0:return [0,math.inf],None
  k='constrained_bounds' if target.startswith('W') else 'paired_price_bounds';v=f[k]
  point=f['constrained_width'] if target.startswith('W') else f['paired_price']
  return ([v[0]/s[1],v[1]/s[0]],point/raw['sd']) if target.endswith('sigma') else (v,point)
 if target.startswith('tail:'):
  _,name,quantity=target.split(':');row=next(t for t in r['tail_queries'] if t['name']==name)
  prob=[keep*row['probability'],min(1,keep*row['probability']+r['residual'])]
  if quantity=='probability':return prob,row['probability']
  if quantity.startswith('no_rare_'):
   n=int(quantity.rsplit('_',1)[1]);fun=lambda p:0 if p==1 else math.exp(n*math.log1p(-p))
   return [fun(prob[1]),fun(prob[0])],row['no_rare_sample'][str(n)]
  q2=[keep*row['raw_second'],keep*row['raw_second']+a['2']]
  abs1=[keep*row['absolute_first'],keep*row['absolute_first']+a['1']]
  if quantity=='raw_second_share':
   total=b['second_interval'];return bounded_ratio(q2[0]/total[1],min(1,q2[1]/total[0]),row[quantity])
  if quantity=='absolute_first_share':
   total=[keep*raw['absolute_first'],keep*raw['absolute_first']+a['1']]
   return bounded_ratio(abs1[0]/total[1],min(1,abs1[1]/total[0]),row[quantity])
  if quantity=='centered_variance_share':
   first=[-abs1[1],-abs1[0]] if name.startswith('left_') and r['domain']=='real' else abs1
   m=b['mean_interval'];m2=[0 if m[0]<=0<=m[1] else min(x*x for x in m),max(x*x for x in m)]
   cross=[-2*x*y for x in m for y in first];v=b['variance_interval']
   low=max(0,q2[0]+min(cross)+m2[0]*prob[0]);high=min(v[1],q2[1]+max(cross)+m2[1]*prob[1])
   return bounded_ratio(low/v[1],min(1,high/v[0]),row[quantity]) if v[0]>0 else ([0,1],row[quantity])
 raise KeyError(target)

def describe(rows,target,alpha):
 pairs=[interval_row(r,target) for r in rows];lo=[p[0][0] for p in pairs];hi=[p[0][1] for p in pairs]
 points=[p[1] for p in pairs];finite=[x for x in points if x is not None and math.isfinite(x)]
 quantiles=[dict(target=target,**quantile_interval(lo,hi,q,alpha,CONFIG['residual_risk_per_population'])) for q in CONFIG['outer_quantiles']]
 return dict(target=target,N_registered=len(rows),N_point_available=len(finite),N_bounded_ratio_numeric_ambiguities=sum(not 0<=x<=1 for x in finite) if target.endswith('_share') else 0,point_quantiles={str(q):float(np.quantile(finite,q)) for q in CONFIG['outer_quantiles']} if finite else {},
  point_mean=float(np.mean(finite)) if len(finite)==len(rows) else None,
  max=float(max(finite)) if finite else None,
  top_one_percent_share=float(sum(sorted(finite)[-max(1,math.ceil(len(finite)*.01)):])/sum(finite)) if finite and min(finite)>=0 and sum(finite)>0 else None,
  quantile_intervals=quantiles,scope='All registered independent population IDs retained. Quantile limits combine residual-risk level shifts with exact binomial ranks, conditional on numerical input accuracy. Point summaries are prefix approximations; no favorable draw selection.')

def mean_check(rows,target,expectation,second_bound,alpha):
 pairs=[interval_row(r,target) for r in rows];points=[p[1] for p in pairs]
 if any(x is None or not math.isfinite(x) for x in points):return dict(target=target,status='UNRESOLVED',reason='Missing/nonfinite draw retained; no finite full-bank mean interval',N=len(rows),analytic_expectation=expectation)
 # A stopper-independent expectation bound controls the normalized prefix bias.
 K=32;B=2*2**(-K)+2**(1-K)/(K-1);D=1+2**(1-K)+2**(2-K)/(K-2)
 p=specification(rows[0]['prior'],rows[0]['domain']);ident=population_identities(p,rows[0]['domain'])
 if p.alpha!=1 or CONFIG['K_checks'][0]!=32:raise ValueError('registered alpha=1/K0=32 prefix-bias derivation required')
 if target=='mean':absolute_base=math.sqrt(ident['E_predictive_2']);bias=B*absolute_base
 elif target in ['variance','mean_squared']:bias=3*B*ident['E_predictive_2']
 else:bias=B*ident['E_predictive_'+target[-1]]
 average=float(np.mean(points));radius=math.sqrt(D*second_bound/(len(rows)*alpha))+bias
 return dict(target=target,N=len(rows),analytic_expectation=expectation,prefix_mean=average,lower=average-radius,upper=average+radius,status='PASS' if average-radius<=expectation<=average+radius else 'UNRESOLVED',
  precision_met=radius<=.15*max(1,abs(expectation)),method='Chebyshev with analytic Jensen second-moment bound plus stopper-independent expected prefix bias; no empirical-variance CLT',bias_upper=bias,confidence=1-alpha,
  interpretation='A compatible broad interval is not precise Monte Carlo verification. Fourth moment is integrable but its mean can be dominated by unseen rare populations.')

def main():
 if not (OUT/'BANKS_COMPLETE.json').exists():raise RuntimeError('Complete fixed banks required; no confidence claims from a cost-selected partial panel')
 review=json.loads((OUT/'QUANTILE_REVIEW.json').read_text())
 if sha(review['data'])!=review['sha256']:raise RuntimeError('quantile review corrupted')
 reviewed=json.loads(Path(review['data']).read_text())['rows']
 destination=OUT/'analysis'/str(time.time_ns());destination.mkdir(parents=True)
 banks=[];manifest=[];flat=[];quantile_rows=[];seen=set();total_functions=0
 for domain in CONFIG['domains']:
  for name in CONFIG['priors']:
   for bank in CONFIG['banks']:
    rows=[];ids=functional_ids(domain,name,bank)
    for i in range(512):
     path=record_path(domain,name,bank,i);r=json.loads(path.read_text());identity=tuple(r['id'])
     if identity in seen or identity!=(domain,name,bank,i):raise RuntimeError('Duplicate/misidentified independent outer draw')
     r['reviewed_quantiles']=reviewed['/'.join(map(str,identity))].get('quantiles',{})
     seen.add(identity);rows.append(r)
     if r['functional_selected']!=(i in ids):raise RuntimeError('Functional subset changed')
     manifest.append(dict(id=r['id'],record_path=str(path),record_sha256=sha(path),prefix_checkpoint=r.get('prefix_checkpoint'),prefix_checkpoint_sha256=r.get('prefix_checkpoint_sha256'),status=r['status'],functional_selected=r['functional_selected'],functional_status=r.get('functionals',{}).get('status','NOT SELECTED')))
     raw=r.get('prefix_raw',{});f=r.get('functionals',{})
     flat.append(dict(domain=domain,prior=name,bank=bank,replicate=i,status=r['status'],g=r.get('g'),K=r.get('K'),residual=r.get('residual'),mean=raw.get('mean'),sd=raw.get('sd'),CV=raw.get('CV'),raw_second=raw.get('raw',{}).get('2'),raw_fourth=raw.get('raw',{}).get('4'),within=raw.get('within_variance'),between=raw.get('between_variance'),functional_selected=r['functional_selected'],functional_status=f.get('status','NOT SELECTED'),width_over_sigma=f.get('width_over_sigma'),price_over_sigma=f.get('price_over_sigma'),value_precision_met=f.get('width_precision_met'),formal_certificate=False,record_sha256=sha(path)))
    targets=['mean','sd','variance','mean_squared','raw2','raw4','within','between']+(['CV'] if domain=='positive' else [])+['Q:'+str(q) for q in CONFIG['quantiles']]
    tailnames=[f'left_{t}' for t in [2,4,8]]+[f'right_{t}' for t in [2,4,8]] if domain=='real' else ['left_exp-2']+[f'right_exp{t}' for t in [2,4,6]]
    targets += ['tail:'+t+':'+k for t in tailnames for k in ['probability','absolute_first_share','raw_second_share','centered_variance_share','no_rare_100','no_rare_500']]
    # Entire family fixed by the protocol's targets, not observed successes.
    family=len(targets)*len(CONFIG['outer_quantiles'])+4*len(CONFIG['outer_quantiles'])+5+len(tailnames)*3+2
    alpha=.05/family
    summaries=[describe(rows,target,alpha) for target in targets]
    for r in summaries:
     quantile_rows.extend(dict(domain=domain,prior=name,bank=bank,**q) for q in r['quantile_intervals'])
    selected=[r for r in rows if r['replicate'] in ids];functional_summaries=[describe(selected,t,alpha) for t in ['W_raw','P_raw','W_sigma','P_sigma']]
    for r in functional_summaries:quantile_rows.extend(dict(domain=domain,prior=name,bank=bank,**q) for q in r['quantile_intervals'])
    p=specification(name,domain);ident=population_identities(p,domain)
    means=[mean_check(rows,t,e,b,alpha) for t,e,b in [
     ('mean',ident['E_predictive_1'],ident['E_predictive_2']),('raw2',ident['E_predictive_2'],ident['E_predictive_4']),('raw4',ident['E_predictive_4'],ident['E_predictive_8']),('variance',ident['E_population_variance'],ident['E_predictive_4']),('mean_squared',ident['E_population_mean_squared'],ident['E_predictive_4'])]]
    tail_means=[];epsilon=math.sqrt(math.log(2/alpha)/(2*512))
    for t in tailnames:
     for k in ['probability','no_rare_100','no_rare_500']:
      pairs=[interval_row(r,'tail:'+t+':'+k) for r in rows]
      low=np.mean([x[0][0] for x in pairs]);high=np.mean([x[0][1] for x in pairs]);point=[x[1] for x in pairs]
      tail_means.append(dict(tail=t,quantity=k,N_outer=512,prefix_mean=float(np.mean(point)) if all(x is not None for x in point) else None,
       lower=max(0,float(low)-epsilon),upper=min(1,float(high)+epsilon),method='Hoeffding for bounded iid outer queries plus residual interval endpoints; no-observation expectation is E[(1-p_F)^n], not (1-E p_F)^n',confidence=1-alpha,precision_met=epsilon<=.025))
    partition=[r['prefix_raw']['latent_partition_mass_theta_above_g'] for r in rows if r['status']!='FAILED']
    part=dict(status='UNRESOLVED',N_registered=512,scope='Latent atom theta>g, not observation tail probability')
    if len(partition)==512:
     rr=max(r['residual'] for r in rows)
     for power,expectation in [(1,.5),(2,.375)]:
      value=float(np.mean(np.array(partition)**power));error=epsilon+2*rr
      part[str(power)]=dict(empirical=value,analytic=expectation,lower=max(0,value-error),upper=min(1,value+error),compatible=abs(value-expectation)<=error)
     part['status']='PASS' if all(part[str(k)]['compatible'] for k in [1,2]) else 'UNRESOLVED'
    fgood=sum(r.get('functionals',{}).get('status')=='REFINED_APPROXIMATION' for r in selected)
    fprecision=sum(r.get('functionals',{}).get('width_precision_met',False) for r in selected)
    total_functions+=len(selected)
    banks.append(dict(domain=domain,prior=name,bank=bank,N_registered=512,N_recorded=len(rows),N_failed=sum(r['status']=='FAILED' for r in rows),N_moment_residual_tolerance_pass=sum(r.get('residual_bounds',{}).get('tolerances_met',False) for r in rows),
     K_counts={str(k):sum(r.get('K')==k for r in rows) for k in CONFIG['K_checks']},family_size=family,alpha_per_interval=alpha,conditional_numerical_scope=True,
     analytical=ident,mean_checks=means,latent_DP_beta_check=part,tail_means=tail_means,summaries=summaries,functional_summaries=functional_summaries,N_functional_registered=len(selected),N_functional_approximate=fgood,N_functional_value_precision_met=fprecision,N_formal_certificates=0,endpoint_qualified=False,exact_contact_event_qualified=False))
 write(destination/'banks.json',dict(banks=banks,N_prior=len(seen),N_functionals=total_functions,N_prior_timing=32,N_scientific_R=0,application_qualification='NOT ESTABLISHED',scope='Fixed generic full-hierarchy prior characterization. No prior reference winner selection, posterior inference or clinical/industrial reliability.'))
 write(destination/'replicate-manifest.json',dict(records=manifest,N_prior=6144,independent_population_IDs=len(seen)))
 for filename,data in [('replicate-summary.csv',flat),('quantile-intervals.csv',quantile_rows)]:
  fields=list(dict.fromkeys(k for r in data for k in r))
  with (destination/filename).open('x',newline='') as f:
   w=csv.DictWriter(f,fields);w.writeheader();w.writerows(data)
 write('ANALYSIS.json',dict(path=str(destination),banks_sha256=sha(destination/'banks.json'),manifest_sha256=sha(destination/'replicate-manifest.json')))
 print(json.dumps(dict(path=str(destination),N_prior=len(seen),N_functionals=total_functions,failed=sum(b['N_failed'] for b in banks),functional_precision_met=sum(b['N_functional_value_precision_met'] for b in banks),formal_certificates=0)),flush=True)
