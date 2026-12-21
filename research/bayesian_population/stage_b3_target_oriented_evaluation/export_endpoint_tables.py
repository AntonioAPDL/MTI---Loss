"""Compact advisor tables of actual posterior estimates; no raw data/banks."""
import csv,sys,json
from pathlib import Path
HERE=Path(__file__).resolve().parent
if __package__:
 from .common import OUT,ROOT as WT
else:OUT=HERE;WT=OUT/'worktree';sys.path.insert(0,str(WT))
from research.bayesian_population.stage_b3_target_oriented_evaluation.common import read,write,sha,accounting

def table(path,rows):
 keys=list(dict.fromkeys(k for r in rows for k in r))
 with path.open('x',newline='') as f:
  w=csv.DictWriter(f,fieldnames=keys);w.writeheader()
  for r in rows:w.writerow({k:json.dumps(v,separators=(',',':')) if isinstance(v,(dict,list)) else v for k,v in r.items()})

def make():
 assert read(OUT/'DERIVED_ANALYSIS_VALIDATED.json')['status']=='PASS';mech=read(OUT/'MECHANISM_VALIDATED.json');S=read(OUT/'SBC_VALIDATED.json');moments=[];actions=[];ranks=[]
 for case in mech['rows']:
  base=dict(id=case['id'],domain=case['domain'],cell=case['cell'],replicate=case['replicate'],oracle=case['oracle'],completed=case['completed'],original_sampling_scope_status=case['status'],validated_shared_state_warning=case['state_warning'])
  for target in ['M2','SD','tail_mass','tail_M2']:
   e=case['actions'][0]['errors'][target];q=e['posterior_quantiles'];moments.append(dict(base,target=target,posterior_mean=e['estimate'],MCSE=e['MCSE'],posterior_q05=q[0] if q else None,posterior_median=q[1] if q else None,posterior_q95=q[2] if q else None,mean_status=e['status'],distribution_status=e['distribution_status'],quantile_CDF_status=e['quantile_CDF_status'],quantile_scope_qualified=e['quantile_scope_qualified'],truth=e['truth'],error=e['error'],relative_floor1_error=e['relative_floor1_error'],working_MC_error_band=e['MC_error_band'],registered_practical_tolerance=e['practical_tolerance'],contrast_direction=e['contrast_direction'],BB_mean=e['BB'],BB_MCSE=e['BB_MCSE'],empirical=e['empirical'],DPM_minus_BB=e['DPM_minus_BB']))
  for a in case['actions']:
   ev=a['event'];actions.append(dict(base,action=a['action'],truth_feasible=a['truth']['q'],mu=a['errors']['mu']['estimate'],mu_MCSE=a['errors']['mu']['MCSE'],tail_M1=a['errors']['tail_M1']['estimate'],tail_M1_status=a['errors']['tail_M1']['status'],content=a['errors']['content']['estimate'],content_MCSE=a['errors']['content']['MCSE'],content_truth=a['errors']['content']['truth'],content_status=a['errors']['content']['status'],standardized_displacement=a['errors']['displacement']['estimate'],D_MCSE=a['errors']['displacement']['MCSE'],D_truth=a['errors']['displacement']['truth'],D_status=a['errors']['displacement']['status'],q_definite_frequency=ev.get('lower'),q_possible_frequency=ev.get('upper'),q_working_bounds=ev.get('working_3MCSE_enclosure'),q_status=ev.get('status'),q_direct_mean_ESS_lower=ev.get('direct_mean_ESS_lower'),q_direct_mean_ESS_upper=ev.get('direct_mean_ESS_upper'),q_violations=ev.get('definite_violations'),q_ambiguities=ev.get('ambiguous_emissions'),q_outer_states=ev.get('outer_states'),q_inner_per_state=ev.get('inner_per_state'),q_emissions=ev.get('emissions'),q_chain_definite=ev.get('chain_definite'),q_chain_possible=ev.get('chain_possible'),qualified_confidently_wrong=a['qualified_confidently_wrong'],BB_q=a['BB']['q'],BB_q_interval=a['BB']['binomial99_interval'],BB_q_status=a['BB']['status']))
 for item in S['per_ID']:
  for r in item.get('targets',[]):ranks.append(dict(id=item['id'],domain=item['domain'],target=r['target'],completed=item['completed'],state_warning=item['state_warning'],rank_lower=r['rank'][0],rank_upper=r['rank'][1],U_lower=r['U_interval'][0],U_upper=r['U_interval'][1],calibration_U_lower=r['calibration_U_interval'][0],calibration_U_upper=r['calibration_U_interval'][1],eligible=r['eligible'],ambiguous=r['ambiguous'],diagnostic_status=r['diagnostic_status'],numerical_status=r.get('rank_numerical_status'),numerical_invalid=r.get('numerical_invalid'),max_absolute_chain_lag64=r['max_absolute_chain_lag64'],sensitivity16=r['sensitivity16'],posterior_interval90=r['posterior_primary_interval90'],truth_interval=r['truth_interval']))
 for name,rows in [('PRIMARY_ENDPOINTS.csv',moments),('FIXED_ACTIONS.csv',actions),('SBC_PER_ID_RANKS.csv',ranks)]:table(OUT/name,rows)
 write('ENDPOINT_TABLES.json',dict(status='PASS',files={name:dict(SHA256=sha(OUT/name),rows=len(rows)) for name,rows in [('PRIMARY_ENDPOINTS.csv',moments),('FIXED_ACTIONS.csv',actions),('SBC_PER_ID_RANKS.csv',ranks)]},scope='All ordinary/oracle cases retained. Posterior intervals, MC bands and across-dataset uncertainty distinct. Original sampling aggregate status is not validated claim qualification. No raw observations or full latent populations.'))
 print('Endpoint/action/rank tables exported',flush=True)
if __name__=='__main__':
 with accounting('B3-export-actual-endpoint-action-rank-tables'):make()
