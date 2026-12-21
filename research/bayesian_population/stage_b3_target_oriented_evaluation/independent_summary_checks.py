"""Independent reductions of saved posterior draws, units, event and count checks."""
import json,math,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
if __package__:
 from .common import OUT,ROOT as WT
else:OUT=HERE;WT=OUT/'worktree';sys.path.insert(0,str(WT))
import numpy as np
from research.bayesian_population.stage_b3_target_oriented_evaluation.common import read,write,accounting,sha
from research.bayesian_population.stage_b3_target_oriented_evaluation.study import load_fit
from research.bayesian_population.stage_b3_target_oriented_evaluation.emissions import FULL,LINEAR

def quantile(values,p):
 x=np.sort(values.reshape(-1));i=(len(x)-1)*p;l=int(math.floor(i));u=int(math.ceil(i));return float(x[l]+(i-l)*(x[u]-x[l]))
def main():
 with accounting('B3-independent-saved-draw-summary-and-denominator-verification'):
  assert (OUT/'EXECUTION_COMPLETE.json').exists();phase=read(OUT/'SCIENTIFIC_FINAL.json');sbc=read(OUT/'SBC_VALIDATED.json');mech=read(OUT/'MECHANISM_VALIDATED.json');results={r['id']:r for r in phase['results']};complete={k:r for k,r in results.items() if r.get('completed')};assert len(results)==102 and sum(r['phase']=='SBC' for r in results.values())==64 and sum(r['phase']=='mechanism' for r in results.values())==38
  assert len(sbc['families'])==16 and len(sbc['per_ID'])==64 and all(r['N_planned']==32 for r in sbc['families']);assert len(mech['rows'])==38 and sum(not r['oracle'] for r in mech['rows'])==32 and sum(r['oracle'] for r in mech['rows'])==6
  selected=['B3-SBC-real-0','B3-SBC-positive-0']+[f'B3-M-{d}-tail3-0'+suffix for d in ['real','positive'] for suffix in ['', '-oracle']]
  if complete:
   selected.append(max(complete,key=lambda k:complete[k]['summary'][0]['tail_M2']['max']))
  unresolved=sorted(k for k,r in complete.items() if r['status']!='QUALIFIED')
  if unresolved:selected.append(unresolved[0])
  records=[]
  for ident in dict.fromkeys(selected):
   if ident not in complete:records.append(dict(id=ident,status='NOT_AVAILABLE',reason=results[ident].get('reason',results[ident]['status'])));continue
   result=complete[ident];identity=read(OUT/'fits'/ident/'identity.json');spec=identity['spec'];arrays=load_fit(spec);raw=arrays['raw'];rb=arrays['RB'];checks=0
   for a in range(raw.shape[3]):
    x=raw[:,:,:,a,:];SD=np.sqrt(x[...,1]-x[...,0]**2);D=(x[...,7]/x[...,6]-x[...,0])/SD
    np.testing.assert_allclose(SD,x[...,2],rtol=1e-12,atol=1e-12);np.testing.assert_allclose(D,x[...,8],rtol=1e-12,atol=1e-12);center=(x[...,6]>=.9)&(np.abs(D)<=.1);assert np.all(x[...,10]<=center) and np.all(center<=x[...,11]);checks+=3
    for i,name in enumerate(FULL):
     v=x[...,i];s=result['summary'][a][name];mean=float(v.sum()/v.size);np.testing.assert_allclose(mean,s['full_mean'],rtol=2e-12,atol=2e-12);expected=[quantile(v,p) for p in [.05,.5,.95]];np.testing.assert_allclose(expected,s['quantiles'],rtol=2e-12,atol=2e-12);checks+=2
    for i,name in enumerate(LINEAR):
     v=rb[:,:,a,i];np.testing.assert_allclose(float(v.sum()/v.size),result['summary'][a][name]['primary_RB_mean'],rtol=2e-12,atol=2e-12);checks+=1
    event=result['qualification']['events'][a];assert event['emissions']==x[...,10].size and event['outer_states']==raw.shape[0]*raw.shape[1] and event['inner_per_state']==4
    assert int(x[...,10].sum())==event['definite_successes'] and int((1-x[...,11]).sum())==event['definite_violations'] and int((x[...,11]-x[...,10]).sum())==event['ambiguous_emissions'];checks+=2
   if spec['phase']=='SBC':assert result['retained_per_chain']==3072
   records.append(dict(id=ident,status='PASS',independent_reduction_checks=checks,source=result['source_commit'],identity_SHA256=sha(OUT/'fits'/ident/'identity.json'),scope='Plain sums, independently interpolated sorted quantiles, SD/D reconstruction and coherent numerical event enclosure/counts; no production summary helper'))
  # All reported mechanism errors and event truth classifications use correct case,
  # matching BB action, physical units and data identities, regardless qualification.
  n=0
  for row in mech['rows']:
   original=row.get('paired_id') or row['id'];identity=read(OUT/'fits'/row['id']/'identity.json') if (OUT/'fits'/row['id']/'identity.json').exists() else None
   if row['oracle']:
    primary=read(OUT/'fits'/row['paired_id']/'identity.json');assert identity['data_SHA256']==primary['data_SHA256'] and identity['spec']['oracle']
   bb=read(OUT/'datasets'/original/'BB.json')
   for action in row['actions']:
    j=action['action'];T=action['truth'];event=action['event'];wrong=bool(not T['q'] and event.get('status','').startswith('QUALIFIED') and event['working_3MCSE_enclosure'][0]>.95);assert wrong==action['qualified_confidently_wrong']
    for key,error in action['errors'].items():
     if error['estimate'] is not None:np.testing.assert_allclose(error['error'],error['estimate']-error['truth'],rtol=2e-12,atol=2e-12)
     assert error['BB']==bb['rows'][j]['means'].get(key);n+=1
  for cell in mech['cells']:
   group=[r for r in mech['rows'] if not r['oracle'] and r['domain']==cell['domain'] and r['cell']==cell['cell']];assert len(group)==4;a=cell['action'];s=sum(r['actions'][a]['qualified_confidently_wrong'] for r in group);u=sum(r['actions'][a]['unresolved_false_confidence'] for r in group);assert cell['false_confidence_missingness_bounds']==[s/4,(s+u)/4]
  write('INDEPENDENT_SUMMARY_VERIFICATION.json',dict(status='PASS',records=records,all_mechanism_action_target_crosschecks=n,core_requested=102,core_completed=len(complete),SBC_families=16,independent_scientific_datasets=96,oracle_same_data_fits=6,all_failed_and_unresolved_denominators_retained=True));print(json.dumps(dict(status='PASS',representative_cases=len(records),all_case_crosschecks=n)),flush=True)

if __name__=='__main__':main()
