"""Bounded registered replay panel; no independent draws or posterior jobs."""
import json,math,time
from pathlib import Path
import numpy as np
from .common import OUT,SOURCE,CONFIG,write,sha,git,require_checks,require_budget,ledger
from .bank_reader import Reader
from .analysis import one,serializable
from .numerical_enclosures import residual_enclosure
from .functional_solver import solve
from .reference import stationary_reference,mp_window
from ..distributions import MixtureDraw

def case(reader,ident):
 start=time.process_time();pop=reader.load(ident,32);original_K=pop.original_K
 delta=CONFIG['residual_risk']['panel_per_order_per_checkpoint']
 history=[];new_continuations=[];stored_refinements=[]
 for K in [32,64,128]:
  if K>32:
   pop=reader.continuation(ident,K)
   (new_continuations if K>original_K else stored_refinements).append(K)
  e=residual_enclosure(pop,delta)
  relative=max(abs(x-1) for x in e['relative_sd'])
  history.append(dict(K=K,residual=pop.residual,relative_SD_uncertainty=relative,displacement_bound=e['displacement_w2']))
  if max(relative,e['displacement_w2'])<=1e-7:break
 d=pop.centered()
 try:
  result=solve(d,e)
  reference=stationary_reference(d)
  agreements={}
  for key,refkey in [('width_sigma','width_sigma'),('price_sigma','price_sigma')]:
   bounds=result.get(key)
   agreements[key]=bool(bounds and bounds[0]-1e-6<=reference[refkey]<=bounds[1]+1e-6)
  result['independent_finite_reference']=reference;result['independent_agreement']=agreements
  if result['status']=='L1_VALUE' and not all(agreements.values()):
   result['status']='UNRESOLVED';result['reason']='Independent finite-reference disagreement; retained without tolerance widening'
  if list(ident) in CONFIG['high_precision_bank_IDs']:
   refs={}
   for name in ['free','constrained']:
    if result.get(name,{}).get('witness'):
     witness=result[name]['witness'];r=mp_window(d,witness['u'],.9)
     width_error=abs(r['normalized_width']-witness['prefix_width'])
     displacement_error=abs(r['displacement']-witness['prefix_displacement'])
     r.update(width_error=width_error,displacement_error=displacement_error,
      status='PASS' if width_error<=1e-8 and displacement_error<=1e-8 else 'UNRESOLVED')
     refs[name]=r
   result['high_precision']=refs
   if len(refs)!=2 or any(r['status']!='PASS' for r in refs.values()):
    result['status']='UNRESOLVED';result['reason']='High-precision verification incomplete or inaccurate'
 except (ArithmeticError,FloatingPointError,OverflowError) as exc:
  result=dict(status='UNRESOLVED',reason=repr(exc),L2=False)
 result.update(id=list(ident),K=pop.K,original_K=original_K,history=history,new_same_stream_checkpoints=new_continuations,
  longer_saved_checkpoints_reused=stored_refinements,original_record_sha256=reader.index[tuple(ident)]['record_sha256'],
  residual_enclosure=e,N_new_independent_populations=0,CPU_seconds_total=time.process_time()-start,
  scope='Full-population value envelopes conditional on numerical inputs and registered residual event; independent reference is a finite-prefix diagnostic')
 return result

def fixture(row,high_precision=True):
 d=MixtureDraw(row['w'],row['theta'],row['v'],row['domain'],offset=row.get('offset',0),scale=row.get('scale',1))
 result=solve(d,c=row['c'],eta=row['eta'])
 if row['eta']==0:
  return dict(id=row['id'],expected_behavior='Equality root enclosure; no positive allowance substituted',status='PASS' if result['status']=='UNRESOLVED_EQUALITY' else 'FAIL',result=result,affected_eta_zero_target='UNRESOLVED')
 reference=stationary_reference(d,row['c'],row['eta'])
 agree=all(result.get(k) and result[k][0]-1e-7<=reference[k]<=result[k][1]+1e-7 for k in ['width_sigma','price_sigma'])
 refs={}
 if high_precision:
  for name in ['free','constrained']:
   witness=result.get(name,{}).get('witness')
   if witness:
    r=mp_window(d,witness['u'],row['c'])
    err=max(abs(r['normalized_width']-witness['prefix_width']),abs(r['displacement']-witness['prefix_displacement']))
    r.update(max_normalized_error=err,status='PASS' if err<=1e-8 else 'FAIL');refs[name]=r
 result['independent_reference']=reference
 return dict(id=row['id'],status='PASS' if result['status']=='L1_VALUE' and agree and (not high_precision or len(refs)==2 and all(r['status']=='PASS' for r in refs.values())) else 'UNRESOLVED',
  result=result,independent_agreement=agree,high_precision=refs)

def profile():
 require_checks()
 if not (OUT/'ORACLES.json').exists():raise RuntimeError('independent analytic oracles required')
 attempt=OUT/'profiles'/str(time.time_ns());attempt.mkdir(parents=True);reader=Reader()
 cheap_rows=[];case_rows=[]
 for ident in CONFIG['profile']['IDs']:
  before=time.process_time()
  try:cr=one(reader,ident)
  except (ArithmeticError,OverflowError,ValueError) as exc:cr=dict(id=ident,status='UNRESOLVED',reason=repr(exc))
  cheap_rows.append(dict(id=ident,CPU_seconds=time.process_time()-before,status=cr['status']))
  write(attempt/('cheap-'+'-'.join(map(str,ident))+'.json'),serializable(cr))
  result=case(reader,ident);case_rows.append(result)
  write(attempt/('case-'+'-'.join(map(str,ident))+'.json'),serializable(result))
 fixtures=json.loads((SOURCE/'fixtures.json').read_text())['engineering']
 fixture_rows=[fixture(r) for r in fixtures]
 write(attempt/'engineering-fixtures.json',serializable(fixture_rows))
 cheap_projection=sum(r['CPU_seconds'] for r in cheap_rows)/4*6144*2
 solve_projection=sum(r['CPU_seconds_total'] for r in case_rows)/4*len(CONFIG['functional_panel'])*2
 remaining=14400-sum(r['CPU_seconds'] for r in ledger())
 can_expand=solve_projection+cheap_projection+1440<remaining and solve_projection<10000 and all(r['status']=='PASS' for r in fixture_rows) and all(r['status']=='L1_CONDITIONAL_NUMERICS' for r in cheap_rows)
 receipt=dict(status='PASS' if can_expand else 'RESOURCE_OR_ENGINEERING_STOP',path=str(attempt),source_commit=git('rev-parse','HEAD'),
  config_sha256=sha(SOURCE/'config.json'),cheap_projection_CPU_seconds=cheap_projection,solver_projection_CPU_seconds=solve_projection,
  remaining_allocation_before_profile_charge=remaining,engineering_case_statuses=[dict(id=r['id'],status=r['status'],CPU_seconds=r['CPU_seconds_total']) for r in case_rows],
  engineering_fixture_statuses=[dict(id=r['id'],status=r['status']) for r in fixture_rows],new_independent_populations=0,can_expand=can_expand,
  source_files={n:sha(SOURCE/n) for n in ['analysis.py','study.py','reference.py','functional_solver.py','numerical_enclosures.py','bank_reader.py','conditional_mc.py']})
 write(attempt/'receipt.json',receipt);write('PROFILE.json',receipt);print(json.dumps(receipt),flush=True)

def main():
 require_checks();profile=json.loads((OUT/'PROFILE.json').read_text())
 if not profile['can_expand']:raise RuntimeError('profile gate refused expansion')
 for name,h in profile['source_files'].items():
  if sha(SOURCE/name)!=h:raise RuntimeError('profiled source changed: '+name)
 attempt=OUT/'solves'/str(time.time_ns());attempt.mkdir(parents=True);reader=Reader();started=time.process_time()
 source=dict(source_commit=git('rev-parse','HEAD'),source_files=profile['source_files'],config_sha256=sha(SOURCE/'config.json'))
 write(attempt/'run-lock.json',source)
 results=[]
 for index,registered in enumerate(CONFIG['functional_panel']):
  ident=registered['id'];require_budget()
  if time.process_time()-started>10000:break
  # Reuse identical engineering cases only after checking locked file hashes.
  if registered['engineering']:
   path=Path(profile['path'])/('case-'+'-'.join(map(str,ident))+'.json')
   result=json.loads(path.read_text());result['engineering_reused']=True
  else:result=case(reader,ident)
  result['registered_reason']=registered['reason'];results.append(result)
  write(attempt/('case-'+'-'.join(map(str,ident))+'.json'),serializable(result))
  if (index+1)%16==0:print(json.dumps(dict(attempted=index+1,requested=321,qualified=sum(r['status']=='L1_VALUE' for r in results),CPU_seconds=time.process_time()-started)),flush=True)
 holdout=json.loads((SOURCE/'fixtures.json').read_text())['holdout']
 fixture_rows=[fixture(r) for r in holdout]
 write(attempt/'holdout-fixtures.json',serializable(fixture_rows))
 receipt=dict(status='COMPLETE' if len(results)==321 else 'PARTIAL_RESOURCE_STOP',path=str(attempt),N_requested=321,N_attempted=len(results),
  N_L1_width=sum(r.get('width_criterion',False) for r in results),N_L1_price=sum(r.get('price_criterion',False) for r in results),
  N_L1_both=sum(r['status']=='L1_VALUE' for r in results),N_unresolved=sum(r['status']!='L1_VALUE' for r in results),N_not_run=321-len(results),
  N_new_independent_populations=0,N_L2=0,CPU_seconds=time.process_time()-started,source_lock_sha256=sha(attempt/'run-lock.json'),
  same_stream_populations_continued=sum(bool(r['new_same_stream_checkpoints']) for r in results),
  same_stream_checkpoints_created=sum(len(r['new_same_stream_checkpoints']) for r in results),
  longer_saved_prefixes_reused=sum(bool(r['longer_saved_checkpoints_reused']) for r in results),
  high_precision_cases=sum(bool(r.get('high_precision')) for r in results),holdout_fixtures=[dict(id=r['id'],status=r['status']) for r in fixture_rows])
 write(attempt/'receipt.json',receipt);write('SOLVE_COMPLETE.json',receipt);print(json.dumps(receipt),flush=True)
