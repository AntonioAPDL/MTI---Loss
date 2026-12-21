"""Registered selected continuation sensitivity, never replaces primary inference."""
import json,math,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
if __package__:
 from .common import OUT,ROOT as WT
else:OUT=HERE;WT=OUT/'worktree';sys.path.insert(0,str(WT))
import numpy as np
from research.bayesian_population.stage_b3_target_oriented_evaluation.common import read,write,configuration,accounting,sha
from research.bayesian_population.stage_b3_target_oriented_evaluation.study import load_fit,load_chain
from research.bayesian_population.stage_b3_target_oriented_evaluation.calibration import ks_bounds
from research.bayesian_population.stage_b3_target_oriented_evaluation.emissions import FULL,LINEAR
if __package__:
 from .derived_analysis_correction_v3 import rank_records,qualification,rank_qualification,distribution_qualification
else:
 from derived_analysis_correction_v3 import rank_records,qualification,rank_qualification,distribution_qualification

def combined(spec):
 new=load_fit(spec);old=[load_chain(Path(spec['continuation_root'])/('chain-'+str(c)))[0] for c in range(4)]
 return {k:np.concatenate([np.asarray([r[k] for r in old]),v],axis=1) for k,v in new.items()}

def make():
 assert (OUT/'EXECUTION_COMPLETE.json').exists();cfg=configuration();S=read(OUT/'SBC_VALIDATED.json');M=read(OUT/'MECHANISM_VALIDATED.json');registration=read(OUT/'SENSITIVITY_REGISTRATION.json');requested=registration['ids'];records={};mechanism=[];actual=[]
 for ident in requested:
  folder=OUT/'fits'/ident;p=folder/'result.json';original=ident.removesuffix('-sensitivity');primary=read(OUT/'fits'/original/'result.json')
  if not p.exists():records[original]=dict(status='SENSITIVITY_INCOMPLETE',targets=[]);actual.append(dict(id=ident,status='INCOMPLETE',primary_id=original));continue
  identity=read(folder/'identity.json');spec=identity['spec'];result=read(p);arrays=combined(spec);q=qualification(result['qualification']);actual.append(dict(id=ident,primary_id=original,status='COMPLETED',original_sampling_scope_status=result['status'],primary_states=primary['retained_per_chain'],additional_states=result['retained_per_chain'],combined_states=arrays['raw'].shape[1],source_commit=result['source_commit'],result_SHA256=sha(p)))
  if spec['phase']=='SBC':
   truth=read(OUT/'datasets'/original/'truth.json');r=rank_records(arrays,truth,spec,cfg);targets=[]
   for row in r['rows']:
    good,status,proof=rank_qualification(q,row['target'],arrays);lags=[abs(v['correlation']) for v in r['correlations'] if v['target']==row['target'] and v['lag']==64 and v['correlation'] is not None];maxlag=max(lags) if lags else None;eligible=good and maxlag is not None and maxlag<=.2 and not row.get('numerical_invalid',False);targets.append(dict(row,eligible=eligible,diagnostic_status=status,max_absolute_chain_lag64=maxlag,calibration_U_interval=row['U_interval'] if eligible else [0.,1.],registered_median_robustness=proof))
   records[original]=dict(status='REGISTERED_SELECTED_CONTINUATION',targets=targets,combined_states=arrays['raw'].shape[1],correlations=r['correlations'])
  else:
   original_row=next(r for r in M['rows'] if r['id']==original);tab={r['variable']:r for r in q['rows']};actions=[]
   for a in range(len(spec['actions'])):
    targets={}
    for target in ['M2','SD','tail_mass','tail_M2','content','displacement','mu','tail_M1','A']:
     name=('RB' if target in LINEAR else 'nested')+str(a)+'_'+target;d=tab[name];summary=result['summary'][a][target];v=summary.get('primary_RB_mean',summary['full_mean']);prior=original_row['actions'][a]['errors'][target];truth=prior['truth'];shift=None if prior['estimate'] is None else v-prior['estimate'];targets[target]=dict(primary_estimate=prior['estimate'],primary_MCSE=prior['MCSE'],primary_status=prior['status'],extended_estimate=v,extended_MCSE=d['mcse_mean'],extended_status=d['status'],truth=truth,extended_error=v-truth,posterior_quantiles=summary['quantiles'],primary_to_extended_shift=shift,scope='Selected computational sensitivity only; primary result retained and actual combined state count explicit')
    actions.append(dict(action=a,targets=targets,event=q['events'][a],primary_event=original_row['actions'][a]['event']))
   mechanism.append(dict(id=ident,primary_id=original,domain=spec['domain'],cell=spec['cell'],replicate=spec['replicate'],oracle=spec.get('oracle',False),primary_states=primary['retained_per_chain'],combined_states=arrays['raw'].shape[1],actions=actions))
 families=[]
 for family in S['families']:
  domain=family['domain'];target=family['target'];intervals=[];extended=failed=0
  for item in S['per_ID']:
   if item['domain']!=domain:continue
   if item['id'] in records:
    r=records[item['id']];extended+=int(r['status']=='REGISTERED_SELECTED_CONTINUATION');failed+=int(r['status']=='SENSITIVITY_INCOMPLETE');row=next((v for v in r['targets'] if v['target']==target),None);intervals.append(row['calibration_U_interval'] if row else [0.,1.])
   else:
    row=next((v for v in item.get('targets',[]) if v['target']==target),None);intervals.append(row['calibration_U_interval'] if row else [0.,1.])
  assert len(intervals)==32;families.append(dict(domain=domain,target=target,N_requested=32,N_selected_extended=extended,N_selected_incomplete=failed,primary_KS=family['KS'],secondary_selected_bank_KS=ks_bounds(intervals),scope='Computationally selected longer banks; diagnostic sensitivity, NOT replacement primary test or new calibration pass'))
 write('SENSITIVITY_ANALYSIS.json',dict(status='DELIVERED',requested=len(requested),completed=sum(r['status']=='COMPLETED' for r in actual),fits=actual,SBC_families=families,SBC_selected_per_ID=records,mechanism_selected=mechanism,registration_SHA256=sha(OUT/'SENSITIVITY_REGISTRATION.json'),scope='No new independent dataset. One registered continuation per selected ID. Primary fixed-length ranks and primary mechanism results remain immutable; selection caveats and failures retained.'))
 print(json.dumps(dict(status='DELIVERED',requested=len(requested),completed=sum(r['status']=='COMPLETED' for r in actual))),flush=True)
if __name__=='__main__':
 with accounting('B3-separate-selected-continuation-sensitivity-analysis'):make()
