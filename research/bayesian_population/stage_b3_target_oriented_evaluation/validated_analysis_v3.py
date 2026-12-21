"""Validated derived-analysis correction01, immutable core bank retained."""
import math
import numpy as np
from scipy.stats import kstest,kstwo
from research.bayesian_population.stage_b3_target_oriented_evaluation.common import OUT,read,write,sha,configuration,accounting
from research.bayesian_population.stage_b3_target_oriented_evaluation.study import load_fit
from research.bayesian_population.stage_b3_target_oriented_evaluation.calibration import ks_bounds
from research.bayesian_population.stage_b3_target_oriented_evaluation.emissions import FULL,LINEAR
from research.bayesian_population.stage_b3_target_oriented_evaluation.analysis import mechanism_result as original_mechanism_result
if __package__:
 from .derived_analysis_correction_v3 import rank_records,corrected_phase,rank_qualification,distribution_qualification,qualification
else:
 from derived_analysis_correction_v3 import rank_records,corrected_phase,rank_qualification,distribution_qualification,qualification
def rank_eligibility(q,target):
 row=next((r for r in q.get('rows',[]) if r['variable']=='draw0_'+target),None)
 return (bool(row and row['status'].startswith('QUALIFIED')),None if row is None else row['status'])
def calibration_result(specs,phase,cfg):
 results={r['id']:r for r in phase['results']};ids=[];M=32;alpha=.05/16
 for spec in specs:
  fit=results[spec['id']];path=OUT/'datasets'/spec['id']/'rank-validated-v2.json';q=qualification(fit.get('qualification',{}));targets=[]
  if fit.get('completed'):
   arrays=load_fit(spec);truth=read(path.with_name('truth.json'))
   if path.exists():ranks=read(path)
   else:ranks=rank_records(arrays,truth,spec,cfg);write(path,ranks)
   for row in ranks['rows']:
    name=row['target'];good,status,robust=rank_qualification(q,name,arrays);row=dict(row,registered_median_robustness=robust);lags=[abs(r['correlation']) for r in ranks['correlations'] if r['target']==name and r['lag']==64 and r['correlation'] is not None];maxlag=max(lags) if lags else None;eligible=good and maxlag is not None and maxlag<=.2 and not row.get('numerical_invalid',False)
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
 phase=corrected_phase(phase);byid={s['id']:s for s in specs}
 for r in phase['results']:
  if not r.get('completed'):continue
  arrays=load_fit(byid[r['id']]);q=r['qualification']
  for row in q['rows']:
   if row['kind']!='distribution':continue
   a=int(row['variable'][4]);target=row['variable'].split('_',1)[1];good,status,robust=distribution_qualification(q,target,arrays,a);row['status']=status;row['registered_median_robustness']=robust
 result=original_mechanism_result(specs,phase,cfg);results={r['id']:r for r in phase['results']}
 for case in result['rows']:
  table={r['variable']:r for r in results[case['id']].get('qualification',{}).get('rows',[])}
  for action in case['actions']:
   for target,error in action['errors'].items():
    row=table.get('draw'+str(action['action'])+'_'+target,{});error['distribution_status']=row.get('status','NOT_EVALUATED');error['quantile_scope_qualified']=row.get('status','').startswith('QUALIFIED') and all(s.startswith('QUALIFIED') for s in error['quantile_CDF_status'])
 result['derived_distribution_checks']='Registered medians, not raw-mean precision; original bank/stop receipts retained'
 return result
