"""Outer-group precision, genuine marginal distributions, separate event scope."""
import math,hashlib
from pathlib import Path
import numpy as np
from .emissions import LINEAR,FULL
from .common import write,sha
from ..stage_b2_posterior_tail_diagnosis.study import assess

RANK_TARGETS=['mu','M2','SD','tail_mass','tail_M2','content','displacement','score']
def needed_for_phase(kind,phase):
 if kind in ['state','distribution','CDF']:return True
 if kind=='expectation':return phase!='SBC'
 return False
def diagnostics(arrays,spec,cfg,dest):
 raw=arrays['raw'];rb=arrays['RB'];chain,states,m,menus,_=raw.shape
 if chain!=4 or rb.shape!=(4,states,menus,7):raise ValueError('four consistent chains/groups required')
 precision=cfg['precision'];columns=[];defs=[];quantiles=[]
 def add(name,data,kind,limit=None,tail=True,detail=None):
  columns.append(data);defs.append(dict(variable=name,kind=kind,limit=limit,tail_ESS=tail,details=detail,required=needed_for_phase(kind,spec['phase'])))
 for a in range(menus):
  for i,name in enumerate(LINEAR):
   mean=float(rb[:,:,a,i].mean());limit=precision[name+'_relative']*max(1,abs(mean)) if name in ['M2','tail_M2'] else precision[name]
   add('RB'+str(a)+'_'+name,rb[:,:,a,i],'expectation',limit)
  for name in ['SD','displacement']:
   add('nested'+str(a)+'_'+name,raw[:,:,:,a,FULL.index(name)].mean(axis=2),'expectation',precision[name])
  for name in ['q_lower','q_upper']:
   add('event'+str(a)+'_'+name,raw[:,:,:,a,FULL.index(name)].mean(axis=2),'event',precision['q'],False)
 add('state_g',arrays['state'][:,:,0],'state',precision['g'] if spec['phase']!='SBC' else None)
 if not spec.get('oracle'):
  add('state_K',arrays['state'][:,:,1],'state',None,False)
 for a in range(menus):
  targets=RANK_TARGETS if a==0 and spec.get('with_score') else [n for n in RANK_TARGETS if n!='score'] if a==0 else ['content','displacement']
  for name in targets:
   data=raw[:,:,:,a,FULL.index(name)];add('draw'+str(a)+'_'+name,data[:,:,0],'distribution')
   for level in precision['CDF_levels']:
    location=float(np.quantile(data,level));group=(data<=location).mean(axis=2);variable='CDF'+str(a)+'_'+name+'_'+str(level)
    add(variable,group,'CDF',precision['CDF_MCSE'],False,dict(level=level,location=location,action=a,target=name))
    quantiles.append((variable,data,level,location))
 values=np.stack(columns,axis=-1)
 if not np.isfinite(values).all():raise ArithmeticError('nonfinite diagnostic input')
 result=assess(values,[r['variable'] for r in defs],dest)
 input_file=Path(dest)/'diagnostic_input.csv'
 if input_file.exists():
  write(Path(dest)/'input-reconstruction.json',dict(CSV_SHA256=sha(input_file),matrix_float64_little_endian_SHA256=hashlib.sha256(np.asarray(values,dtype='<f8').tobytes()).hexdigest(),shape=list(values.shape),columns=[r['variable'] for r in defs],method='Exact matrix reconstructed from saved raw/RB/state NPZ arrays and registered diagnostic source; format %.17g, chain/iteration prefixes. R output and input hash retained; remove only new redundant intermediate CSV after success. Failed R call retains input.'))
  input_file.unlink()
 table={r['variable']:r for r in result['variables']};rows=[]
 for definition,column in zip(defs,columns):
  r=table[definition['variable']];constant=bool(np.unique(column).size<2);keys=['rhat','ess_bulk','mcse_mean']+(['ess_tail'] if definition['tail_ESS'] else [])
  valid=all(r.get(k) is not None and math.isfinite(r[k]) for k in keys)
  passed=valid and not constant and r['rhat']<=precision['rhat'] and r['ess_bulk']>=precision['ess'] and (not definition['tail_ESS'] or r['ess_tail']>=precision['ess']) and (definition['limit'] is None or r['mcse_mean']<=definition['limit'])
  row={**definition,**r,'constant':constant,'status':'PASS' if passed else 'UNRESOLVED'}
  rows.append(row)
 byname={r['variable']:r for r in rows};bands=[]
 for variable,data,level,location in quantiles:
  se=byname[variable]['mcse_mean'];probabilities=[max(0,level-2*se),min(1,level+2*se)] if se is not None else None
  bands.append(dict(variable=variable,level=level,value=location,CDF_MCSE=se,value_band=np.quantile(data,probabilities).tolist() if probabilities else None,scope='Grouped CDF Monte Carlo sensitivity, not a posterior credible interval or exact quantile confidence set'))
 events=[]
 for a in range(menus):
  lo=raw[:,:,:,a,10].mean(axis=2);hi=raw[:,:,:,a,11].mean(axis=2);amb=float((hi-lo).mean());l=byname['event'+str(a)+'_q_lower'];u=byname['event'+str(a)+'_q_upper']
  passed=l['status']==u['status']=='PASS' and amb<=precision['ambiguity'];se=max(l['mcse_mean'] or 0,u['mcse_mean'] or 0)
  events.append(dict(action=a,status='PASS' if passed else 'UNRESOLVED',lower=float(lo.mean()),upper=float(hi.mean()),ambiguity=amb,MCSE_lower=l['mcse_mean'],MCSE_upper=u['mcse_mean'],working_3MCSE_enclosure=[max(0,float(lo.mean())-3*se),min(1,float(hi.mean())+3*se)] if passed else [0.,1.],chain_means=lo.mean(axis=1).tolist(),constant=l['constant'] or u['constant'],approval='No claim' if not passed else 'Qualified MC precision only; not frequentist reliability'))
 agreements=[]
 raw_indices=[0,1,3,4,5,6,7]
 for a in range(menus):
  for j,index in enumerate(raw_indices):
   delta=(raw[:,:,:,a,index].mean(axis=2)-rb[:,:,a,j]).mean(axis=1);se=float(delta.std(ddof=1)/2)
   agreements.append(dict(action=a,target=LINEAR[j],difference=float(delta.mean()),four_independent_chain_mean_SE=se,chain_differences=delta.tolist(),scope='Paired expectation agreement diagnostic; no redundant raw arithmetic-mean precision prerequisite. Independent exact/numerical tests establish conditional estimator identity.'))
 required=[r for r in rows if r['required']];failed=[r['variable'] for r in required if r['status']!='PASS']
 return localize(arrays,spec,cfg,dict(status='PASS' if not failed else 'UNRESOLVED',unresolved_required=failed,rows=rows,quantiles=bands,events=events,RB_agreement=agreements,method=result['method'],outer_states_per_chain=states,inner_per_state=m,inner_draws_are_not_independent_outer_states=True))

def summary(arrays):
 raw=arrays['raw'];rb=arrays['RB'];out=[]
 for a in range(raw.shape[3]):
  targets={}
  for i,name in enumerate(FULL):
   x=raw[:,:,:,a,i];targets[name]=dict(full_mean=float(x.mean()),quantiles=np.quantile(x,[.05,.5,.95]).tolist(),max=float(x.max()))
  for i,name in enumerate(LINEAR):targets[name]['primary_RB_mean']=float(rb[:,:,a,i].mean())
  out.append(targets)
 return out


def block_se(x):
 """Working batch-means MCSE; 16 contiguous batches, no inner flattening."""
 a=np.asarray(x);k=min(16,len(a)//8);n=len(a)//k
 if k<4:return float('inf')
 means=a[:k*n].reshape(k,n).mean(axis=1)
 return float(means.std(ddof=1)/math.sqrt(k))
def contrasts(x,limit):
 """A priori working chain/block equivalence screen, not nonrejection."""
 means=x.mean(axis=1);se=[block_se(v) for v in x];pairs=[]
 for i in range(4):
  for j in range(i):pairs.append(dict(chains=[j,i],difference=float(means[i]-means[j]),working_upper=abs(float(means[i]-means[j]))+2*math.hypot(se[i],se[j])))
 blocks=[]
 for c in range(4):
  a,b=np.array_split(x[c],2);delta=float(a.mean()-b.mean());blocks.append(dict(chain=c,early_minus_late=delta,working_upper=abs(delta)+2*math.hypot(block_se(a),block_se(b))))
 return dict(limit=limit,pairs=pairs,blocks=blocks,stable=all(r['working_upper']<=limit for r in pairs+blocks),scope='Conservative working batch-MC band; stationarity not proved, precision may be insufficient')
def localize(arrays,spec,cfg,result):
 raw=arrays['raw'];state=arrays['state'];rows=result['rows'];tab={r['variable']:r for r in rows};state_rows=[r for r in rows if r['kind']=='state']
 def mixes(r):return not r['constant'] and r['rhat'] is not None and r['rhat']<=1.01 and (r['ess_bulk'] or 0)>=400 and (not r['tail_ESS'] or (r['ess_tail'] or 0)>=400)
 warning=not all(mixes(r) for r in state_rows);severe=any(r['rhat'] is None or r['rhat']>1.05 or (r['ess_bulk'] or 0)<100 or (r['tail_ESS'] and (r['ess_tail'] or 0)<100) for r in state_rows)
 couplings=[]
 for r in rows:
  name=r['variable'];kind=r['kind'];mix=mixes(r);prec=r['limit'] is None or (r['mcse_mean'] is not None and r['mcse_mean']<=r['limit'])
  if kind=='state':
   r.update(status='QUALIFIED' if mix else 'MIXING_UNRESOLVED',legacy_MCSE_benchmark_pass=(r['mcse_mean'] is not None and r['mcse_mean']<=cfg['precision']['g']) if name=='state_g' else None,MCSE_over_SD=r['mcse_mean']/r['sd'] if r['mcse_mean'] is not None and (r.get('sd') or 0)>0 else None,required=False,claim='State exploration; g absolute mean MCSE descriptive only');continue
  if name.startswith('RB'):
   action=int(name[2]);target=name.split('_',1)[1];x=arrays['RB'][:,:,action,LINEAR.index(target)]
  elif name.startswith('nested'):
   action=int(name[6]);target=name.split('_',1)[1];x=raw[:,:,:,action,FULL.index(target)].mean(axis=2)
  elif name.startswith('draw'):
   action=int(name[4]);target=name.split('_',1)[1];x=raw[:,:,0,action,FULL.index(target)]
  elif kind=='CDF':
   detail=r['details'];x=(raw[:,:,:,detail['action'],FULL.index(detail['target'])]<=detail['location']).mean(axis=2)
  else:
   action=int(name[5]);x=raw[:,:,:,action,FULL.index(name.split('_',1)[1])].mean(axis=2)
  tolerance=2*r['limit'] if kind=='expectation' and r['limit'] is not None else .1*float(np.std(x)) if kind=='distribution' else .05
  contrast=contrasts(x,tolerance);r['chain_block_contrasts']=contrast;r['state_warning']=warning;r['required']=False
  r['claim']={'expectation':'posterior expectation','distribution':'genuine marginal/rank','CDF':'quantile CDF probability','event':'joint fixed-action event'}[kind]
  if not mix:status='EVENT_UNRESOLVED' if kind=='event' else 'MIXING_UNRESOLVED'
  elif not prec:status='IMPRECISE'
  elif warning and (severe or not contrast['stable']):status='MIXING_UNRESOLVED'
  else:status='QUALIFIED_TARGET_WITH_STATE_WARNING' if warning else 'QUALIFIED'
  r['status']=status
  if kind in ['expectation','distribution']:
   cor=[float(np.corrcoef(state[c,:,0],x[c])[0,1]) for c in range(4)];couplings.append(dict(variable=name,chain_g_correlations=[v if math.isfinite(v) else None for v in cor]))
 for event in result['events']:
  a=event['action'];lo=raw[:,:,:,a,10];hi=raw[:,:,:,a,11];l=tab['event'+str(a)+'_q_lower'];u=tab['event'+str(a)+'_q_upper'];passed=all(r['status'].startswith('QUALIFIED') for r in [l,u]) and event['ambiguity']<=cfg['precision']['ambiguity']
  event.update(status=('QUALIFIED_TARGET_WITH_STATE_WARNING' if warning else 'QUALIFIED') if passed else 'EVENT_UNRESOLVED',working_3MCSE_enclosure=[max(0,float(lo.mean())-3*l['mcse_mean']),min(1,float(hi.mean())+3*u['mcse_mean'])] if passed else [0.,1.],state_warning=warning,definite_successes=int(lo.sum()),possible_successes=int(hi.sum()),definite_violations=int((1-hi).sum()),ambiguous_emissions=int((hi-lo).sum()),outer_states=raw.shape[0]*raw.shape[1],inner_per_state=raw.shape[2],emissions=int(lo.size),chain_definite=lo.mean(axis=(1,2)).tolist(),chain_possible=hi.mean(axis=(1,2)).tolist(),approval='Qualified working MC assessment only' if passed else 'Descriptive frequencies; no qualified approval')
 primary=[]
 if spec['phase']!='SBC':
  for r in rows:
   if r['kind']=='expectation' and r['variable'].split('_',1)[1] in ['M2','SD','tail_mass','tail_M2','content','displacement']:primary.append(r)
   if r['kind']=='distribution' or (r['kind']=='CDF' and r['details']['target'] in ['M2','SD','tail_mass','tail_M2','content','displacement']):primary.append(r)
 else:primary=[r for r in rows if r['kind']=='distribution']
 result.update(status='QUALIFIED' if all(r['status'].startswith('QUALIFIED') for r in primary) else 'UNRESOLVED',primary_stop_targets=[r['variable'] for r in primary],unresolved_required=[r['variable'] for r in primary if not r['status'].startswith('QUALIFIED')],state_warning=warning,severe_state_warning=severe,g_target_coupling=couplings,scope='Per target/estimator/claim. Local warnings never veto unrelated scientific IDs; mean/CDF/q misses do not disqualify SBC rank by themselves.')
 return registered_qualification(arrays,result)


def registered_qualification(arrays,result):
 """One canonical registered classification; no mean gate for genuine ranks."""
 from .derived_analysis_correction_v3 import qualification,distribution_qualification
 q=qualification(result)
 for row in q['rows']:
  if row['kind']=='distribution':
   action=int(row['variable'][4]);target=row['variable'].split('_',1)[1]
   _,status,proof=distribution_qualification(q,target,arrays,action)
   row['status']=status;row['registered_median_robustness']=proof
 table={r['variable']:r for r in q['rows']}
 q['unresolved_required']=[name for name in q['primary_stop_targets'] if not table[name]['status'].startswith('QUALIFIED')]
 q['status']='UNRESOLVED' if q['unresolved_required'] else 'QUALIFIED'
 q['registered_classifier']='V3 direct-mean ESS, severe-state precedence, genuine-draw median robustness'
 return q
