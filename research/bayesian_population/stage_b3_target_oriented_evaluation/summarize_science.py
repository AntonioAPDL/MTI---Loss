"""Full-denominator descriptive results; no fit, tuning, or outcome-based selection."""
import sys,math,json
from pathlib import Path
from collections import Counter
import numpy as np
HERE=Path(__file__).resolve().parent
if __package__:
 from .common import OUT,ROOT as WT
else:OUT=HERE;WT=OUT/'worktree';sys.path.insert(0,str(WT))
from research.bayesian_population.stage_b3_target_oriented_evaluation.common import read,write,sha,accounting

def qualified(status):return str(status).startswith('QUALIFIED')
def finite_summary(values):
 values=[float(v) for v in values if v is not None and math.isfinite(float(v))]
 return dict(N=len(values),minimum=min(values) if values else None,median=float(np.median(values)) if values else None,maximum=max(values) if values else None)
def target_summary(group,target):
 es=[r['actions'][0]['errors'][target] for r in group];good=[e for e in es if qualified(e['status'])];contrast=[e for e in es if e['contrast_valid']]
 return dict(N_planned=len(group),N_completed=sum(r['completed'] for r in group),status_counts=dict(Counter(e['status'] for e in es)),distribution_status_counts=dict(Counter(e['distribution_status'] for e in es)),N_mean_qualified=len(good),N_quantile_scope_qualified=sum(e['quantile_scope_qualified'] for e in es),N_direction_assessable=len(contrast),clear_underestimations=sum(e['contrast_direction']=='CLEAR_UNDERESTIMATION' for e in es),clear_overestimations=sum(e['contrast_direction']=='CLEAR_OVERESTIMATION' for e in es),posterior_mean_all_descriptive=finite_summary(e['estimate'] for e in es),posterior_SD_via_90pct_width_all_descriptive=finite_summary(e['posterior_quantiles'][2]-e['posterior_quantiles'][0] if e['posterior_quantiles'] else None for e in es),MCSE_all=finite_summary(e['MCSE'] for e in es),qualified_errors=finite_summary(e['error'] for e in good),qualified_absolute_error=finite_summary(abs(e['error']) for e in good if e['error'] is not None),same_data_BB_absolute_error_all=finite_summary(abs(e['BB']-e['truth']) if e['BB'] is not None else None for e in es),DPM_absolute_error_less_than_BB_among_mean_qualified=sum(abs(e['error'])<abs(e['BB']-e['truth']) for e in good if e['error'] is not None and e['BB'] is not None),N_BB_comparable_mean_qualified=sum(e['error'] is not None and e['BB'] is not None for e in good),scope='Case-level descriptive ranges and conditional complete-case comparisons; not repeated-data operating characteristics or superiority. No continuous missingness worst-case bound.')
def event_summary(group,action):
 actions=[r['actions'][action] for r in group];infeasible=[a for a in actions if not a['truth']['q']];feasible=[a for a in actions if a['truth']['q']];assessed=[a for a in infeasible if a['event_qualified']];wrong=sum(a['qualified_confidently_wrong'] for a in infeasible);unresolved=sum(not a['event_qualified'] for a in infeasible);N=len(actions)
 return dict(action=action,N_planned=N,N_completed=sum(r['completed'] for r in group),N_truth_infeasible=len(infeasible),N_truth_feasible=len(feasible),N_q_qualified=sum(a['event_qualified'] for a in actions),N_q_qualified_truth_infeasible=len(assessed),q_status_counts=dict(Counter(a['event'].get('status','NOT_RUN_RESOURCE') for a in actions)),qualified_false_confidence=wrong,N_unresolved_truth_infeasible=unresolved,false_confidence_missingness_bounds_over_planned=[wrong/N,(wrong+unresolved)/N] if N else None,conditional_infeasible_missingness_bounds=[wrong/len(infeasible),(wrong+unresolved)/len(infeasible)] if infeasible else None,high_empirical_q_lower_frequency_infeasible=[dict(id=r['id'],frequency=r['actions'][action]['event'].get('lower'),status=r['actions'][action]['event'].get('status'),working_band=r['actions'][action]['event'].get('working_3MCSE_enclosure')) for r in group if not r['actions'][action]['truth']['q'] and r['actions'][action]['event'].get('lower',0)>.95],BB_q_qualified=sum(qualified(a['BB']['status']) for a in actions),BB_qualified_false_confidence=sum(not a['truth']['q'] and qualified(a['BB']['status']) and a['BB']['binomial99_interval'][0]>.95 for a in actions),BB_high_q_infeasible_descriptive=sum(a['BB']['q']>.95 for a in infeasible),feasible_q_lower_frequencies=finite_summary(a['event'].get('lower') for a in feasible),infeasible_q_lower_frequencies=finite_summary(a['event'].get('lower') for a in infeasible),scope='All planned case/action denominators. Missingness intervals are logical bounds, not confidence intervals. Qualified working MC bands and empirical frequencies are distinct. Two actions on one dataset are not independent replications.')
def main():
 assert read(OUT/'DERIVED_ANALYSIS_VALIDATED.json')['status']=='PASS'
 M=read(OUT/'MECHANISM_VALIDATED.json');S=read(OUT/'SBC_VALIDATED.json');ordinary=[r for r in M['rows'] if not r['oracle']];oracles=[r for r in M['rows'] if r['oracle']];groups=[]
 for domain in ['real','positive']:
  for cell in ['ALL','body-only','tail0','tail1','tail3','OBSERVED_REMOTE']:
   group=[r for r in ordinary if r['domain']==domain and (cell=='ALL' or cell=='OBSERVED_REMOTE' and r['cell'] in ['tail1','tail3'] or r['cell']==cell)]
   groups.append(dict(domain=domain,cell=cell,N_planned=len(group),targets={t:target_summary(group,t) for t in ['M2','SD','tail_mass','tail_M2','mu','content','A','displacement']},actions=[event_summary(group,a) for a in [0,1]]))
 contrasts=[];byid={r['id']:r for r in ordinary}
 for r in oracles:
  p=byid[r['paired_id']];targets={}
  for target in ['M2','SD','tail_mass','tail_M2','mu','content','displacement']:
   a=p['actions'][0]['errors'][target];b=r['actions'][0]['errors'][target];se=math.hypot(a['MCSE'],b['MCSE']) if a['MCSE'] is not None and b['MCSE'] is not None else None;delta=b['estimate']-a['estimate'] if a['estimate'] is not None and b['estimate'] is not None else None
   targets[target]=dict(ordinary=a['estimate'],oracle=b['estimate'],truth=a['truth'],oracle_minus_ordinary=delta,independent_MCSE=se,working_3MCSE_band=[delta-3*se,delta+3*se] if delta is not None and se is not None else None,ordinary_status=a['status'],oracle_status=b['status'],both_mean_qualified=qualified(a['status']) and qualified(b['status']),absolute_error_change=abs(b['error'])-abs(a['error']) if a['error'] is not None and b['error'] is not None else None)
  contrasts.append(dict(id=r['id'],paired_id=p['id'],domain=r['domain'],cell=r['cell'],targets=targets,scope='Constrained known-partition conditional counterfactual, not pure numerical repair. Positive single-body-cluster logvariance cap .25 excludes true body logvariance1; ordinary DPM may use multiple body clusters. Correlation/contrast does not identify a unique causal mechanism.'))
 result=dict(status='DESCRIPTIVE_ANALYSIS_COMPLETE',validated_SBC_SHA256=sha(OUT/'SBC_VALIDATED.json'),validated_mechanism_SHA256=sha(OUT/'MECHANISM_VALIDATED.json'),SBC_families=Counter(r['verdict'] for r in S['families']),SBC_rank_eligible_range=finite_summary(r['N_rank_eligible'] for r in S['families']),groups=groups,all_ordinary_actions=[event_summary(ordinary,a) for a in [0,1]],oracle_contrasts=contrasts,scope='No automatic utility/calibration verdict. Own-model SBC and deliberately misspecified conditional-count mechanisms answer different questions. Body-only/count0 observation laws coincide; their population truths differ. Four cases/cell cannot prove reliability or superiority.')
 write('SCIENTIFIC_INTERPRETATION_TABLES.json',result)
 print(json.dumps(dict(SBC_families=result['SBC_families'],ordinary_completed=M['ordinary_completed'],oracle_completed=M['oracle_completed'],actions=result['all_ordinary_actions'])),flush=True)
if __name__=='__main__':
 with accounting('B3-full-denominator-scientific-interpretation-tables'):main()
