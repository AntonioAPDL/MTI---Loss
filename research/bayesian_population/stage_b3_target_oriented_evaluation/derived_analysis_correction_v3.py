"""Derived-analysis correction01; immutable core sampling source unchanged."""
import copy,math
import numpy as np
from research.bayesian_population.engines import generator
from research.bayesian_population.stage_b3_target_oriented_evaluation.emissions import FULL,enclosures
from research.bayesian_population.stage_b2_posterior_tail_diagnosis.calibration import interval_rank
def rank_records(arrays,truth,spec,cfg):
 raw=arrays['raw'];errors=arrays['errors'];N=raw.shape[1];spacing=cfg['SBC']['rank_spacing_outer_states'];indices=N-1-spacing*np.arange(7,-1,-1)
 if indices.min()<0:raise ValueError('too few states for registered rank schedule')
 rows=[];rng=generator(cfg['master_seed'],970,spec['domain']=='positive',spec['replicate']);correlations=[]
 for target in cfg['SBC']['targets']:
  t=FULL.index(target);intervals=[];sensitivity=[];unbounded=[];invalid=False
  for c in range(4):
   for i in indices:
    interval=enclosures(raw[c,i,0,0],errors[c,i,0])[target]
    if np.isnan(interval).any():invalid=True;interval=[-math.inf,math.inf]
    if not np.isfinite(interval).all():unbounded.append(dict(chain=c,index=int(i),bound=[None if not math.isfinite(float(v)) else float(v) for v in interval]))
    intervals.append(interval)
   for lag in [32,64,128]:
    x=raw[c,:,0,0,t];cor=float(np.corrcoef(x[:-lag],x[lag:])[0,1]) if len(x)>lag and np.std(x)>0 else None;cor=cor if cor is not None and math.isfinite(cor) else None;correlations.append(dict(target=target,chain=c,lag=lag,correlation=cor))
  rank=([0,32] if invalid else interval_rank(truth['bounds'][target],intervals,rng));jitter=float(rng.random());M=len(intervals);U=[(rank[0]+jitter)/(M+1),(rank[1]+jitter)/(M+1)]
  sub=np.asarray(intervals).reshape(4,8,2)[:,::2,:].reshape(16,2);r16=interval_rank(truth['bounds'][target],sub,rng);j16=float(rng.random())
  rows.append(dict(target=target,rank=rank,M=M,U_interval=U,truth_interval=[None if not math.isfinite(float(v)) else float(v) for v in truth['bounds'][target]],ambiguous=rank[0]!=rank[1],sensitivity16=dict(rank=r16,U_interval=[(r16[0]+j16)/17,(r16[1]+j16)/17]),numerical_invalid=invalid,numerical_unbounded_draws=unbounded,rank_numerical_status='NUMERICAL_UNRESOLVED' if invalid else 'SBC_RANK_AMBIGUOUS' if unbounded else 'FINITE_WORKING_ENCLOSURES',posterior_interval_endpoints=[[None if not math.isfinite(float(v)) else float(v) for v in row] for row in intervals]))
 return dict(rows=rows,correlations=correlations,indices=indices.tolist(),draws_per_chain=8,actual_spacing_outer_states=spacing,scope='Approximate MCMC SBC; first genuine inner draw only. Four independent chains; correlated within-chain draw limitations retained.')



def corrected_phase(phase):
 result=copy.deepcopy(phase)
 for r in result['results']:
  if 'qualification' in r:r['qualification']=qualification(r['qualification'])
 result['derived_analysis_correction']='01/02/03; original sampling banks and stop receipts retained, intended claim diagnostics re-evaluated'
 return result


def median_se(x):
 k=min(16,len(x)//8);n=len(x)//k
 if k<4:return float('inf')
 batch=np.median(x[:k*n].reshape(k,n),axis=1)
 return float(batch.std(ddof=1)/math.sqrt(k))
def median_contrasts(x):
 """Frozen median/SD convention; working batch-median uncertainty, no proof."""
 limit=.1*float(np.std(x));centers=np.median(x,axis=1);se=[median_se(v) for v in x];pairs=[];blocks=[]
 for i in range(4):
  for j in range(i):pairs.append(dict(chains=[j,i],difference=float(centers[i]-centers[j]),working_upper=abs(float(centers[i]-centers[j]))+2*math.hypot(se[i],se[j])))
 for c in range(4):
  a,b=np.array_split(x[c],2);delta=float(np.median(a)-np.median(b));blocks.append(dict(chain=c,early_minus_late=delta,working_upper=abs(delta)+2*math.hypot(median_se(a),median_se(b))))
 return dict(stable=all(r['working_upper']<=limit for r in pairs+blocks),limit=limit,pairs=pairs,blocks=blocks,method='Medians, not arithmetic expectation precision;16 contiguous batch medians for working MC sensitivity, no exact equivalence/convergence proof')
def distribution_qualification(q,target,arrays,action=0):
 q=qualification(q)
 r=next((v for v in q.get('rows',[]) if v['variable']=='draw'+str(action)+'_'+target),None)
 direct=bool(r and not r['constant'] and r['rhat'] is not None and r['rhat']<=1.01 and (r['ess_bulk'] or 0)>=400 and (r['ess_tail'] or 0)>=400)
 if not direct:return False,'MIXING_UNRESOLVED',dict(reason='Direct genuine-draw exploration/ESS not qualified')
 if not q.get('state_warning'):return True,'QUALIFIED',dict(reason='Direct genuine-draw diagnostics pass; no shared-state warning')
 if q.get('severe_state_warning'):return False,'MIXING_UNRESOLVED',dict(reason='Severe shared-state warning; no unconditional promotion')
 x=arrays['raw'][:,:,0,action,FULL.index(target)];robust=median_contrasts(x)
 return robust['stable'],('QUALIFIED_TARGET_WITH_STATE_WARNING' if robust['stable'] else 'MIXING_UNRESOLVED'),robust

def rank_qualification(q,target,arrays):
 return distribution_qualification(q,target,arrays,0)


def mean_ess(row):
 sd=row.get('sd');se=row.get('mcse_mean')
 if sd is None or se is None or sd<=0 or se<=0 or not math.isfinite(sd) or not math.isfinite(se):return None
 value=(sd/se)**2
 return value if math.isfinite(value) else None

def qualification(q):
 """Intended direct-mean ESS and claim precedence; original rows immutable."""
 q=copy.deepcopy(q);rows=q.get('rows',[]);states=[r for r in rows if r['kind']=='state'];q.setdefault('original_sampling_state_warning',q.get('state_warning',False));q.setdefault('original_sampling_severe_state_warning',q.get('severe_state_warning',False))
 def direct(row,mean=False):
  ess=mean_ess(row) if mean else row.get('ess_bulk');rhat=row.get('rhat');tail_ok=mean or not row.get('tail_ESS',True) or (row.get('ess_tail') or 0)>=400
  return not row.get('constant',False) and rhat is not None and rhat<=1.01 and ess is not None and ess>=400 and tail_ok
 if states:
  q['state_warning']=not all(direct(r,r['variable']=='state_K') for r in states);severe=[]
  for r in states:
   ess=mean_ess(r) if r['variable']=='state_K' else r.get('ess_bulk');severe.append(r.get('rhat') is None or r['rhat']>1.05 or ess is None or ess<100 or (r['variable']!='state_K' and (r.get('ess_tail') or 0)<100))
  q['severe_state_warning']=any(severe)
 for r in rows:
  r.setdefault('original_sampling_status',r['status']);r['mean_effective_sample_size']=mean_ess(r);kind=r['kind']
  if kind=='state':
   r['status']='QUALIFIED' if direct(r,r['variable']=='state_K') else 'MIXING_UNRESOLVED';continue
  if kind=='distribution':continue # Genuine-draw median robustness needs arrays.
  mix=direct(r,kind in ['CDF','event']);precision=r['limit'] is None or (r['mcse_mean'] is not None and r['mcse_mean']<=r['limit']);r['mean_precision_status']='WITHIN_REGISTERED_BENCHMARK' if precision else 'IMPRECISE';r['state_warning']=q.get('state_warning',False)
  stable=not q.get('state_warning') or (not q.get('severe_state_warning') and r.get('chain_block_contrasts',{}).get('stable',False))
  if not mix or not stable:r['status']='EVENT_UNRESOLVED' if kind=='event' else 'MIXING_UNRESOLVED'
  elif not precision:r['status']='EVENT_UNRESOLVED' if kind=='event' else 'IMPRECISE'
  else:r['status']='QUALIFIED_TARGET_WITH_STATE_WARNING' if q.get('state_warning') else 'QUALIFIED'
 tab={r['variable']:r for r in rows}
 for event in q.get('events',[]):
  a=event['action'];lo=tab['event'+str(a)+'_q_lower'];hi=tab['event'+str(a)+'_q_upper'];event.setdefault('original_sampling_status',event['status']);passed=lo['status'].startswith('QUALIFIED') and hi['status'].startswith('QUALIFIED') and event['ambiguity']<=.001
  event['status']=('QUALIFIED_TARGET_WITH_STATE_WARNING' if q.get('state_warning') else 'QUALIFIED') if passed else 'EVENT_UNRESOLVED';event['working_3MCSE_enclosure']=[max(0,event['lower']-3*lo['mcse_mean']),min(1,event['upper']+3*hi['mcse_mean'])] if passed else [0.,1.];event['direct_mean_ESS_lower']=mean_ess(lo);event['direct_mean_ESS_upper']=mean_ess(hi);event['state_warning']=q.get('state_warning',False);event['approval']='Qualified working MC assessment only' if passed else 'Descriptive frequencies, no qualified approval'
 return q
