"""Full-denominator target-level SBC and matched controlled-case summaries."""
import math
import numpy as np
from scipy.stats import kstest,kstwo
from .common import OUT,read,write,sha,configuration,accounting
from .study import load_fit
from .calibration import rank_records,ks_bounds
from .emissions import FULL,LINEAR

def rank_eligibility(q,target):
 row=next((r for r in q.get('rows',[]) if r['variable']=='draw0_'+target),None)
 return (bool(row and row['status'].startswith('QUALIFIED')),None if row is None else row['status'])
def calibration_result(specs,phase,cfg):
 results={r['id']:r for r in phase['results']};ids=[];M=32;alpha=.05/16
 for spec in specs:
  fit=results[spec['id']];path=OUT/'datasets'/spec['id']/'rank-primary.json';q=fit.get('qualification',{});targets=[]
  if fit.get('completed'):
   arrays=load_fit(spec);truth=read(path.with_name('truth.json'))
   if path.exists():ranks=read(path)
   else:ranks=rank_records(arrays,truth,spec,cfg);write(path,ranks)
   for row in ranks['rows']:
    name=row['target'];good,status=rank_eligibility(q,name);lags=[abs(r['correlation']) for r in ranks['correlations'] if r['target']==name and r['lag']==64 and r['correlation'] is not None];maxlag=max(lags) if lags else None;eligible=good and maxlag is not None and maxlag<=.2
    x=arrays['raw'][:,:,0,0,FULL.index(name)];lo,hi=np.quantile(x,[.05,.95]);tb=truth['bounds'][name];targets.append(dict(**row,eligible=eligible,diagnostic_status=status,max_absolute_chain_lag64=maxlag,lag_warning=maxlag is not None and maxlag>.1,calibration_U_interval=row['U_interval'] if eligible else [0.,1.],sensitivity_U_interval=row['sensitivity16']['U_interval'] if eligible else [0.,1.],posterior_primary_interval90=[float(lo),float(hi)],truth_credible_interval_definite=bool(tb[0]>=lo and tb[1]<=hi),truth_credible_interval_possible=bool(tb[1]>=lo and tb[0]<=hi),scope='Genuine marginal draws. Rank eligibility independent of RB mean, quantile-CDF and q precision. All nominal ranks retained; excluded formal values replaced by full admissible range.'))
   ids.append(dict(id=spec['id'],domain=spec['domain'],completed=True,state_warning=q['state_warning'],targets=targets,correlations=ranks['correlations'],rank_path=str(path),rank_SHA256=sha(path)))
  else:ids.append(dict(id=spec['id'],domain=spec['domain'],completed=False,state_warning=None,targets=[],reason=fit.get('reason',fit.get('status'))))
 families=[]
 for domain in ['real','positive']:
  subset=[r for r in ids if r['domain']==domain];assert len(subset)==32
  for target in cfg['SBC']['targets']:
   intervals=[];sensitive=[];nominal=[];hist=np.zeros(33,int);missing=ambiguous=warnings=0;lags=[]
   for item in subset:
    row=next((r for r in item['targets'] if r['target']==target),None)
    if row is None:intervals.append([0.,1.]);sensitive.append([0.,1.]);missing+=1;continue
    nominal.append(row['U_interval']);intervals.append(row['calibration_U_interval']);sensitive.append(row['sensitivity_U_interval']);missing+=int(not row['eligible']);ambiguous+=int(row['ambiguous'] and row['eligible']);warnings+=int(bool(item['state_warning']));lags.append(row['max_absolute_chain_lag64'])
    if row['eligible'] and not row['ambiguous']:hist[row['rank'][0]]+=1
   bounds=ks_bounds(intervals);verdict='EVIDENCE_OF_DEPARTURE' if bounds['p_upper']<alpha else 'NO_DETECTED_DEPARTURE_AT_RESOLUTION' if bounds['p_lower']>=alpha else 'INCONCLUSIVE';a=np.asarray(intervals);grid=np.linspace(0,1,201);F_L=(a[:,1,None]<=grid).mean(axis=0);F_U=(a[:,0,None]<=grid).mean(axis=0);critical=float(kstwo.isf(alpha,32))
   families.append(dict(domain=domain,target=target,verdict=verdict,N_planned=32,N_generated=32,N_completed=sum(r['completed'] for r in subset),N_rank_eligible=32-missing,N_missing_or_unqualified=missing,N_ambiguous_eligible=ambiguous,N_state_warnings=warnings,KS=bounds,sensitivity16_KS=ks_bounds(sensitive),critical_value=critical,alpha=alpha,rank_histogram=hist.tolist(),nominal_all_completed_KS_secondary=ks_bounds(nominal) if nominal else None,rank_mean_enclosure=a.mean(axis=0).tolist(),central90_rank_fraction_enclosure=[float(np.mean((a[:,0]>=.05)&(a[:,1]<=.95))),float(np.mean((a[:,1]>=.05)&(a[:,0]<=.95)))],max_absolute_chain_lag64=max([v for v in lags if v is not None],default=None),ECDF=dict(grid=grid.tolist(),lower=F_L.tolist(),upper=F_U.tolist(),uniform_simultaneous_KS_band_lower=np.maximum(0,grid-critical).tolist(),uniform_simultaneous_KS_band_upper=np.minimum(1,grid+critical).tolist()),scope='Conditional approximate MCMC finite-rank reference; unknowns retain32 denominator. Nonrejection is not calibration proof. Pointwise physical posterior intervals have separate quantile MC uncertainty.'))
 return dict(source_commit=phase['results'][0].get('source_commit'),outer_datasets=64,primary_fixed_stored_states=3072,primary_draws=32,families=families,per_ID=ids,scope='Sixteen preregistered families; SBC departures alone do not establish systemic software invalidity or block mechanisms.')

def mechanism_result(specs,phase,cfg):
 from .science import bb_reference
 from .decomposition import decompose
 results={r['id']:r for r in phase['results']};rows=[]
 for spec in specs:
  fit=results[spec['id']];origin=spec.get('paired_id',spec['id']);truth=read(OUT/'datasets'/origin/'truth.json');bb=bb_reference(spec,cfg);actions=[];q=fit.get('qualification',{});tab={r['variable']:r for r in q.get('rows',[])}
  for j,T in enumerate(truth['values']):
   errors={}
   for name in ['mu','M2','SD','tail_mass','tail_M1','tail_M2','content','A','displacement']:
    key=('RB' if name in LINEAR else 'nested')+str(j)+'_'+name;diag=tab.get(key,{});summary=fit.get('summary',[{} for _ in spec['actions']])[j].get(name,{});mean=summary.get('primary_RB_mean',summary.get('full_mean'));true=T.get(name)
    if name=='A' and true is None:true=T['content']*(T['mu']+T['displacement']*T['SD'])
    delta=mean-true if mean is not None and true is not None else None;se=diag.get('mcse_mean');margin=.1*max(1,abs(true)) if name=='M2' else .005 if name=='tail_mass' else None;num=1e-7+1e-8*max(1,abs(mean or 0));band=[delta-3*se-num,delta+3*se+num] if delta is not None and se is not None else None
    contrast_valid=diag.get('status','') in ['QUALIFIED','QUALIFIED_TARGET_WITH_STATE_WARNING','IMPRECISE'] and diag.get('rhat',100)<=1.01 and (diag.get('ess_bulk') or 0)>=400
    direction='CLEAR_UNDERESTIMATION' if contrast_valid and margin is not None and band and band[1]<-margin else 'CLEAR_OVERESTIMATION' if contrast_valid and margin is not None and band and band[0]>margin else 'NO_RESOLVED_PRACTICAL_DIRECTION'
    errors[name]=dict(estimate=mean,truth=true,error=delta,relative_floor1_error=None if delta is None else delta/max(1,abs(true)),MCSE=se,status=diag.get('status','NOT_RUN_RESOURCE'),posterior_quantiles=summary.get('quantiles'),quantile_CDF_status=[tab.get('CDF'+str(j)+'_'+name+'_'+str(p),{}).get('status','NOT_EVALUATED') for p in [.05,.5,.95]],MC_error_band=band,practical_tolerance=margin,contrast_direction=direction,contrast_valid=contrast_valid,BB=bb['rows'][j]['means'].get(name),BB_MCSE=bb['rows'][j]['MCSEs'].get(name),empirical=bb['empirical'][j].get(name),DPM_minus_BB=None if mean is None or bb['rows'][j]['means'].get(name) is None else mean-bb['rows'][j]['means'][name],scope='MC band is working computational assessment, not repeated-sample confidence. IMPRECISE remains labelled even when a large contrast is directionally clear.')
   event=q.get('events',[{} for _ in spec['actions']])[j];qualified=event.get('status','').startswith('QUALIFIED');enclosure=event.get('working_3MCSE_enclosure',[0.,1.]);wrong=bool(not T['q'] and qualified and enclosure[0]>.95)
   actions.append(dict(action=j,truth=T,errors=errors,event=event,event_qualified=qualified,qualified_confidently_wrong=wrong,unresolved_false_confidence=bool(not T['q'] and not qualified),BB=bb['rows'][j],empirical=bb['empirical'][j],false_nonapproval_feasible_descriptive=bool(T['q'] and (event.get('lower',0)<.95))))
  decomposition=decompose(spec,cfg=cfg) if fit.get('completed') else None
  rows.append(dict(id=spec['id'],domain=spec['domain'],cell=spec['cell'],replicate=spec['replicate'],oracle=spec.get('oracle',False),paired_id=spec.get('paired_id'),completed=bool(fit.get('completed')),status=fit['status'],state_warning=q.get('state_warning'),actions=actions,decomposition=decomposition,CPU_seconds=fit.get('CPU_seconds')))
 cells=[]
 for domain in ['real','positive']:
  for cell in cfg['mechanisms']['cells']:
   group=[r for r in rows if r['domain']==domain and r['cell']==cell and not r['oracle']];assert len(group)==4
   for action in [0,1]:
    s=sum(r['actions'][action]['qualified_confidently_wrong'] for r in group);u=sum(r['actions'][action]['unresolved_false_confidence'] for r in group);cells.append(dict(domain=domain,cell=cell,action=action,N_planned=4,N_completed=sum(r['completed'] for r in group),qualified_false_confidence=s,unresolved_false_confidence=u,false_confidence_missingness_bounds=[s/4,(s+u)/4],scope='Binary missingness bounds, not confidence intervals or unconditional reliability. Continuous values remain case-level; no finite worst-case bound.'))
 return dict(ordinary_planned=32,oracle_planned=6,ordinary_completed=sum(r['completed'] and not r['oracle'] for r in rows),oracle_completed=sum(r['completed'] and r['oracle'] for r in rows),rows=rows,cells=cells,scope='Four independent conditional-count datasets/cell. All ordinary, oracle and comparator IDs retained; no pooled efficacy or superiority claim.')
