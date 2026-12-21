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
 return dict(status='PASS' if not failed else 'UNRESOLVED',unresolved_required=failed,rows=rows,quantiles=bands,events=events,RB_agreement=agreements,method=result['method'],outer_states_per_chain=states,inner_per_state=m,inner_draws_are_not_independent_outer_states=True)

def summary(arrays):
 raw=arrays['raw'];rb=arrays['RB'];out=[]
 for a in range(raw.shape[3]):
  targets={}
  for i,name in enumerate(FULL):
   x=raw[:,:,:,a,i];targets[name]=dict(full_mean=float(x.mean()),quantiles=np.quantile(x,[.05,.5,.95]).tolist(),max=float(x.max()))
  for i,name in enumerate(LINEAR):targets[name]['primary_RB_mean']=float(rb[:,:,a,i].mean())
  out.append(targets)
 return out
