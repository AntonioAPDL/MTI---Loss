"""Bounded persistent supervisor: T audit, interleaved102 fits, local analysis."""
import argparse,fcntl,json,os,time,subprocess,sys
from pathlib import Path
import numpy as np
from .common import OUT,ROOT,SOURCE,read,write,sha,git,configuration,guards,ledger,accounting,charge,preservation
from .study import run_jobs,load_chain,load_fit,identity_seed
from .science import require,sbc_specs,mechanism_specs
from .validated_analysis_v3 import calibration_result,mechanism_result
from .diagnostics import diagnostics

def T_specs(cfg):
 old=Path(read(OUT/'B2R_READBACK.json')['root']);result=[]
 for ident in cfg['T']['old_ids']:
  prior=read(old/'fits'/ident/'identity.json')['spec'];oldcfg=read(old/'worktree/research/bayesian_population/stage_b2r_precision_tail_diagnosis/config.json');s=dict(prior,id='B3-T-'+ident,phase='T',kind='continuation',continuation_root=str(old/'fits'/ident),continuation_seed=oldcfg['master_seed']+identity_seed(ident),continuation_emission_seed=oldcfg['master_seed']+identity_seed(ident+'emission'))
  result.append(s)
 return result

def audit_T(cfg):
 receipt=OUT/'T-original-readback.json'
 if not receipt.exists():
  with accounting('B3-T-readonly-original-diagnostic-reproduction'):
   records=[]
   for spec in T_specs(cfg):
    oldrows=[load_chain(Path(spec['continuation_root'])/('chain-'+str(c)))[0] for c in range(4)];arrays={k:np.asarray([r[k] for r in oldrows]) for k in oldrows[0]};old=read(Path(spec['continuation_root'])/'result.json');q=diagnostics(arrays,spec,cfg,OUT/'T-audit'/spec['id']/'original');g=next(r for r in q['rows'] if r['variable']=='state_g');prior=next(r for r in old['qualification']['rows'] if r['variable']=='state_g')
    assert all(abs(g[k]-prior[k])<1e-10 for k in ['mean','mcse_mean','rhat','ess_bulk','ess_tail']);records.append(dict(id=spec['id'],original_g=g,B3_reanalysis=q,old_result_SHA256=sha(Path(spec['continuation_root'])/'result.json'),old_summary_reproduced=True))
   write(receipt,dict(status='PASS',records=records,scope='Same archived B2R bank reanalysis, not independent validation; historical outcomes unchanged'))
 return run_jobs(T_specs(cfg),'T')

def balanced(specs):
 def key(s):return (s.get('replicate',0),0 if s['phase']=='SBC' else 1,s.get('cell',''),0 if s['domain']=='real' else 1,bool(s.get('oracle')))
 # Firstwave:4 SBC/domain plus one ordinary replicate/cell, then remaining
 # fixed interleave. Oracle IDs follow their paired ordinary in shared pool.
 first=[s for s in specs if (s['phase']=='SBC' and s['replicate']<4) or (s['phase']=='mechanism' and s['replicate']==0 and not s.get('oracle'))]
 order=[]
 a=sorted([s for s in first if s['phase']=='SBC'],key=key);b=sorted([s for s in first if s['phase']=='mechanism'],key=key)
 for x,y in zip(a,b):order.extend([x,y])
 selected={s['id'] for s in order};rest=sorted([s for s in specs if s['id'] not in selected],key=key)
 from itertools import zip_longest
 for x,y in zip_longest([s for s in rest if s['phase']=='SBC'],[s for s in rest if s['phase']=='mechanism']):
  if x is not None:order.append(x)
  if y is not None:order.append(y)
 return order

def sensitivity_specs(specs,phase,cfg):
 result={r['id']:r for r in phase['results']};selected=[];reserved=0;spent=sum(r['CPU_seconds'] for r in ledger());ceiling=min(57600,max(0,288000-25200-3600-spent))
 for s in balanced(specs):
  r=result[s['id']]
  if not r.get('completed'):continue
  q=r['qualification'];needed=bool(q['unresolved_required'])
  if s['phase']=='SBC':
   arrays=load_fit(s);x=arrays['raw'][:,:,0,0,:];needed=needed or any(abs(np.corrcoef(x[c,:-64,k],x[c,64:,k])[0,1])>.2 for c in range(4) for k in [0,1,2,3,5,6,8,12])
  if not needed:continue
  cap=800 if s['n']==50 else 1300
  if reserved+cap+96>ceiling:continue
  selected.append(dict(s,id=s['id']+'-sensitivity',continuation_root=str(OUT/'fits'/s['id']),continuation_seed=cfg['master_seed']+identity_seed(s['id']),continuation_emission_seed=cfg['master_seed']+identity_seed(s['id']+'emission'),continuation_CPU_cap=cap,primary_id=s['id'],sensitivity=True));reserved+=cap+96
 return selected,dict(maximum_reserved_seconds=reserved,available_sensitivity_seconds=ceiling,selection='Computational primary-target/rank diagnostics only; no truth/rank/error/q outcome. Fixed balanced ID priority. Core102 and matched references completed first; delivery7h and extra1h analysis protected.')

def status():
 cfg=configuration();jobs=list((OUT/'jobs'/'scientific').glob('*/launch.json'));done=list((OUT/'jobs'/'scientific').glob('*/completion.json'));fits=list((OUT/'fits').glob('B3-*/result.json'));charged=sum(r['CPU_seconds'] for r in ledger());counts={}
 for p in fits:
  r=read(p);key=r['phase'];counts[key]=counts.get(key,0)+int(r.get('completed',False))
 return dict(charged_CPU_hours=charged/3600,planned_CPU_hours=64,hard_CPU_hours=80,scientific_launches=len(jobs),scientific_completed_jobs=len(done),completed_fits_by_phase=counts,active_or_unreconciled=len(jobs)-len(done),execution_complete=(OUT/'EXECUTION_COMPLETE.json').exists())

def execute():
 cfg=configuration();guards(True);preservation();reg=read(OUT/'LOCKED_REGISTRATION.json');assert reg['source_commit']==git('rev-parse','HEAD')
 tests=read(OUT/'PREFLIGHT_PASS.json');assert tests['status']=='PASS' and tests['code_files']=={p.name:sha(p) for p in SOURCE.glob('*.py')} and tests['config_SHA256']==sha(SOURCE/'config.json');require(dict(systemic_correctness='PASS',resource_safety='PASS'),'SBC')
 T=audit_T(cfg)
 with accounting('B3-scientific-independent-generation'):
  sbc=sbc_specs(cfg);mech=mechanism_specs(cfg);specs=balanced(sbc+mech);assert len(sbc)==64 and len(mech)==38 and len(specs)==102
  if not (OUT/'SCIENTIFIC_MANIFEST.json').exists():write('SCIENTIFIC_MANIFEST.json',dict(source_commit=reg['source_commit'],config_SHA256=sha(SOURCE/'config.json'),ids=[{k:v for k,v in s.items() if k not in ['data','oracle_labels']} for s in specs],data_hashes={s['id']:__import__('hashlib').sha256(np.asarray(s['data'],dtype='<f8').tobytes()).hexdigest() for s in specs},scope='102 planned fits, 96 independent scientific datasets; six same-data oracle contrasts. No truth/labels in ordinary fitter specs.'))
 phase=run_jobs(specs,'scientific')
 # One exact checkpoint resume after a timeout/external interruption. Numerical
 # exceptions are retained and never repeatedly retried for favorable output.
 interrupted=[]
 for spec in specs:
  r=next(v for v in phase['results'] if v['id']==spec['id'])
  if r.get('completed') or r['status']=='NOT RUN':continue
  receipts=sorted((OUT/'fits'/spec['id']).glob('interruption-*.json'))
  if not receipts or read(receipts[-1])['exception'] in ['TimeoutError','InterruptedError']:interrupted.append(spec)
 if interrupted:
  recovered=run_jobs(interrupted,'core-recovery');replacement={r['id']:r for r in recovered['results']};phase=dict(phase,results=[replacement.get(r['id'],r) for r in phase['results']]);phase['N_completed']=sum(bool(r.get('completed')) for r in phase['results']);phase['N_qualified']=sum(r.get('status')=='QUALIFIED' for r in phase['results']);phase['recovery_attempts']=len(interrupted)
 if not (OUT/'SCIENTIFIC_FINAL.json').exists():write('SCIENTIFIC_FINAL.json',phase)
 with accounting('B3-primary-scientific-analysis-and-matched-references'):
  if not (OUT/'SBC_PRIMARY.json').exists():write('SBC_PRIMARY.json',calibration_result(sbc,phase,cfg))
  if not (OUT/'MECHANISM_PRIMARY.json').exists():write('MECHANISM_PRIMARY.json',mechanism_result(mech,phase,cfg))
 with accounting('B3-fixed-computational-sensitivity-selection'):
  selected,reservation=sensitivity_specs(specs,phase,cfg) if phase['N_completed']==102 else ([],dict(reason='Core102 incomplete; prioritize core and delivery, no optional extension'))
  if not (OUT/'SENSITIVITY_REGISTRATION.json').exists():write('SENSITIVITY_REGISTRATION.json',dict(ids=[s['id'] for s in selected],**reservation))
 optional=run_jobs(selected,'sensitivity') if selected else dict(N_requested=0,N_completed=0,results=[])
 write('EXECUTION_COMPLETE.json',dict(status='SCIENTIFIC_EXECUTION_FINISHED',source_commit=reg['source_commit'],UTC=time.time(),T_completed=T['N_completed'],planned_scientific_fits=102,completed_scientific_fits=phase['N_completed'],resource_stop=phase['resource_stop'],sensitivity_requested=len(selected),sensitivity_completed=optional['N_completed'],delivery='Pending actual analysis verification, documents, recovery and Git readback'))
 print(json.dumps(status()),flush=True)

def main():
 parser=argparse.ArgumentParser();parser.add_argument('command',choices=['execute','status']);a=parser.parse_args()
 if a.command=='status' or (OUT/'EXECUTION_COMPLETE.json').exists():print(json.dumps(status()),flush=True);return
 with (OUT/'supervisor.lock').open('a') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);execute()
if __name__=='__main__':main()
