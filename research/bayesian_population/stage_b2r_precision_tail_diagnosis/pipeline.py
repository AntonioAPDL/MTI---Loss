"""Registered R0-R6 execution; scientific stages derive gates from actual files."""
import argparse,json,sys,time
from .common import OUT,SOURCE,ROOT,configuration,guards,read,write,sha,git,preservation,accounting
from .study import run_jobs
from .science import require,sbc_specs,calibration_result,mechanism_specs,mechanism_result
def tests_receipt():
 records=sorted(OUT.glob('TESTS-*.json'),key=lambda p:int(p.stem.split('-')[-1]))
 return read(records[-1]) if records else None
def gate_status():
 tests=tests_receipt();R0='PASS' if (OUT/'AUDIT.json').exists() and read(OUT/'AUDIT.json')['status']=='PASS' else 'NOT RUN';R1='NOT RUN';R2='NOT RUN';R3='NOT RUN';R4='NOT RUN'
 if R0=='PASS':
  try:preservation()
  except (AssertionError,FileNotFoundError):R0='UNRESOLVED'
 if tests and tests['status']=='PASS':
  core=['common.py','emissions.py','diagnostics.py','study.py','calibration.py','science.py','decomposition.py','pipeline.py'];valid=tests.get('config_SHA256')==sha(SOURCE/'config.json') and all(tests['source_files'].get(n)==sha(SOURCE/n) for n in core)
  R1='PASS' if valid else 'UNRESOLVED'
 if (OUT/'qualification.json').exists():
  q=read(OUT/'qualification.json');expected=configuration()['qualification'];byid={r['id']:r for r in q['results']}
  valid=len(expected)==q['N_requested']==q['N_attempted']==q['N_qualified'] and set(byid)=={r['id'] for r in expected}
  for spec in expected:
   p=OUT/'fits'/spec['id']/'result.json';identity=OUT/'fits'/spec['id']/'identity.json'
   if not p.exists() or not identity.exists():valid=False;continue
   result=read(p);ident=read(identity)
   if result.get('status')!='PASS' or result.get('chains')!=4 or result.get('identity_SHA256')!=sha(identity) or ident['spec']!=spec or ident['config_SHA256']!=sha(SOURCE/'config.json'):valid=False
  R2='PASS' if valid and R0==R1=='PASS' else 'UNRESOLVED'
 if (OUT/'SBC_RESULTS.json').exists():
  r=read(OUT/'SBC_RESULTS.json');valid=r.get('config_SHA256')==sha(SOURCE/'config.json') and r.get('outer_datasets')==64 and len(r.get('rows',[]))==16 and len(r.get('per_ID',[]))==64
  for row in r.get('per_ID',[]):
   if row.get('qualified') and (not __import__('pathlib').Path(row['rank_path']).exists() or sha(row['rank_path'])!=row['rank_SHA256']):valid=False
  R3=r['status'] if R2=='PASS' and valid else 'UNRESOLVED'
 if (OUT/'MECHANISM_RESULTS.json').exists():R4=read(OUT/'MECHANISM_RESULTS.json')['status'] if R3=='PASS' else 'UNRESOLVED'
 return dict(R0=R0,R1=R1,R2=R2,R3=R3,R4=R4,R5='NOT ESTABLISHED',R6='NOT RUN')
def audit():
 from ..stage_b2_posterior_tail_diagnosis.delivery import verify
 from ..dpm_target_qualification.model import design_a
 for d,sd,cap in [('real',2,4),('positive',1,.25)]:
  p=design_a(d);assert (p.alpha,p.variance_shape,p.variance_scale,p.mean_precision,p.variance_min,p.global_sd,p.variance_max,p.offset,p.anchor)==(1,3,.25,.25,0,sd,cap,0,1)
 result=dict(status='PASS',preservation=preservation(),B2_compact_evidence=verify(ROOT),base=configuration()['base'],authorization_SHA256=sha(OUT/'AUTHOR_AUTHORIZATION.json'),brief_SHA256=sha(OUT/'IMPLEMENTATION_BRIEF.txt'),source_commit=git('rev-parse','HEAD'),historical_readback_SHA256=sha(OUT/'B2_READBACK.json'),profile_SHA256=sha(OUT/'PROFILE.json'),projection_SHA256=sha(OUT/'DESIGN_AND_PROJECTION.json'),actual_allocation_hours=64,prior_unchanged=True)
 write('AUDIT.json',result);return result
def not_run(phase,gates):
 cfg=configuration();ids=[]
 if phase=='SBC':ids=['B2R-SBC-'+d+'-'+str(i) for d in ['real','positive'] for i in range(cfg['SBC']['replicates_per_domain'])]
 else:
  for d in ['real','positive']:
   for cell in cfg['mechanisms']['cells']:
    for i in range(4):
     ident='B2R-M-'+d+'-'+cell+'-'+str(i);ids.append(ident)
     if i==0 and cell!='body-only':ids.append(ident+'-oracle')
 p=OUT/(phase+'_NOT_RUN.json')
 if not p.exists():write(p,dict(status='NOT RUN',N_requested=len(ids),N_attempted=0,N_generated=0,IDs=ids,dependency=gates,reason='Registered prerequisite not passed; do not generate scientific data or substitute engineering fixtures',ordinary_independent_datasets=64 if phase=='SBC' else 32,additional_oracle_fits=0 if phase=='SBC' else 6,redundant_body_oracle_not_requested=0 if phase=='SBC' else 2))
def execute():
 guards(True);tests=tests_receipt();assert tests and tests['status']=='PASS'
 if not (OUT/'AUDIT.json').exists():
  with accounting('B2R-audit'):audit()
 if not (OUT/'qualification.json').exists():run_jobs(configuration()['qualification'],'qualification')
 gates=gate_status();print(json.dumps(gates),flush=True)
 if gates['R2']!='PASS':not_run('SBC',gates);not_run('mechanism',gates);return gates
 assert read(OUT/'SBC_POWER.json')['status']=='PASS'
 require(gates,'SBC')
 with accounting('B2R-scientific-SBC-generation'):specs=sbc_specs(configuration())
 phase=run_jobs(specs,'SBC')
 if not (OUT/'SBC_RESULTS.json').exists():
  with accounting('B2R-scientific-SBC-scoring'):write('SBC_RESULTS.json',calibration_result(specs,phase,configuration()))
 gates=gate_status();print(json.dumps(gates),flush=True)
 if gates['R3']!='PASS':not_run('mechanism',gates);return gates
 require(gates,'mechanism')
 with accounting('B2R-mechanism-generation'):specs=mechanism_specs(configuration())
 phase=run_jobs(specs,'mechanism')
 if not (OUT/'MECHANISM_RESULTS.json').exists():
  with accounting('B2R-mechanism-scoring-and-BB'):write('MECHANISM_RESULTS.json',mechanism_result(specs,phase,configuration()))
 return gate_status()
def main():
 p=argparse.ArgumentParser();p.add_argument('command',choices=['status','execute','audit']);a=p.parse_args()
 if a.command=='status':print(json.dumps(gate_status(),indent=2));return
 if a.command=='audit':
  with accounting('B2R-audit'):print(json.dumps(audit()));return
 completed=OUT/'EXECUTION_COMPLETE.json'
 if completed.exists():
  record=read(completed);assert record['status']=='COMPLETE'
  print(json.dumps(dict(status='ALREADY COMPLETE',recorded_run_source=record['source_commit'],recorded_gates=record['gates'],current_readback=gate_status())));return
 lock=OUT/'supervisor.lock'
 import fcntl
 with lock.open('a') as f:
  try:fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
  except BlockingIOError:raise RuntimeError('B2R supervisor already active')
  try:result=execute();write('EXECUTION_COMPLETE.json',dict(status='COMPLETE',gates=result,UTC=time.time(),source_commit=git('rev-parse','HEAD')));print(json.dumps(result),flush=True)
  except BaseException as e:write('SUPERVISOR_INTERRUPTION-'+str(time.time_ns())+'.json',dict(type=type(e).__name__,message=str(e)));raise
if __name__=='__main__':main()
