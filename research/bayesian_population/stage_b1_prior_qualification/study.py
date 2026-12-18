"""Bounded serial prior-only banks; immutable records and exact prefix resume."""
import hashlib,json,math,os,subprocess,time,traceback
from pathlib import Path
import numpy as np
from .common import *
from .prior import specification,population_identities
from .population import Prefix,prefix_raw,residual_bounds,quantile_sandwich,tail_queries
from .functionals import evaluate

def functional_ids(domain,prior,bank):
 N=CONFIG['populations_per_bank'];k=CONFIG['functional_subset_per_bank']
 return set(sorted(range(N),key=lambda i:hashlib.sha256('|'.join(map(str,[CONFIG['version'],domain,prior,bank,i,'functional'])).encode()).digest())[:k])

def record_path(domain,prior,bank,i,pilot=False):
 return safe_path(('timing' if pilot else 'banks')+'/'+domain+'/'+prior+'/bank-'+str(bank)+'/records/'+str(i).zfill(4)+'.json')

def serialize(value):
 if isinstance(value,dict):return {k:serialize(v) for k,v in value.items()}
 if isinstance(value,(list,tuple)):return [serialize(v) for v in value]
 if isinstance(value,np.generic):value=value.item()
 if isinstance(value,float) and not math.isfinite(value):return {'nonfinite':str(value),'status':'UNRESOLVED'}
 return value

def one(domain,prior,bank,i,functional=False,pilot=False):
 path=record_path(domain,prior,bank,i,pilot)
 if path.exists():
  r=json.loads(path.read_text())
  if r['configuration_sha256']!=sha(SOURCE/'config.json') or r['id']!=[domain,prior,bank,i]:raise ValueError('record ID/config mismatch; no overwrite')
  if r.get('prefix_checkpoint'):
   p=Path(r['prefix_checkpoint']);rec=json.loads(p.read_text())
   if sha(p)!=r['prefix_checkpoint_sha256'] or sha(safe_path(rec['arrays']))!=rec['array_sha256']:raise ValueError('corrupt completed prefix')
  return r
 require_allocation();require_g1();start=time.process_time();history=[]
 record=dict(id=[domain,prior,bank,i],domain=domain,prior=prior,bank=bank,replicate=i,purpose='TIMING_ONLY' if pilot else 'REGISTERED_PRIOR_BANK',configuration_sha256=sha(SOURCE/'config.json'),N_scientific_R=0,functional_selected=functional)
 prefix=None;checkpoint=None
 try:
  prefix=Prefix(domain,prior,bank,i)
  parent=path.parent.parent/'prefixes'/str(i).zfill(4)
  saved=sorted(parent.glob('K*.json')) if parent.exists() else []
  if saved:
   checkpoint=max(saved,key=lambda p:int(p.stem[1:]));prefix=Prefix.restore(checkpoint)
  for j,K in enumerate(CONFIG['K_checks']):
   if K<len(prefix.w):continue
   prefix.extend(K);bound=residual_bounds(prefix,j)
   cp=parent/('K'+str(K).zfill(4))
   if not cp.with_suffix('.json').exists():checkpoint=prefix.checkpoint(cp)
   else:checkpoint=cp.with_suffix('.json')
   history.append(dict(K=K,residual=prefix.residual,tolerances_met=bound['tolerances_met'],omitted_abs_moments_upper=bound['omitted_abs_moments_upper']))
   if bound['tolerances_met']:break
  raw=prefix_raw(prefix);d=prefix.mixture()
  record.update(status='REFINED_APPROXIMATION' if bound['tolerances_met'] else 'UNRESOLVED',g=prefix.g,alpha=prefix.p.alpha,K=len(prefix.w),residual=prefix.residual,log_residual=prefix.log_residual,prefix_raw=raw,residual_bounds=bound,refinement_history=history,
   quantiles={str(q):dict(point=float(d.quantile(q)),lower=quantile_sandwich(d,prefix.residual,q)[0],upper=quantile_sandwich(d,prefix.residual,q)[1],status='REFINED_APPROXIMATION') for q in CONFIG['quantiles']},
   tail_queries=tail_queries(prefix),prefix_checkpoint=str(checkpoint),prefix_checkpoint_sha256=sha(checkpoint),
   scope='True infinite-DP prior represented by normalized prefix with explicit residual-risk accounting; point floating arithmetic is not formal interval certification.')
  record['IQR_prefix']=record['quantiles']['0.75']['point']-record['quantiles']['0.25']['point']
  record['quantile_asymmetry_prefix']=(record['quantiles']['0.75']['point']+record['quantiles']['0.25']['point']-2*record['quantiles']['0.5']['point'])/record['IQR_prefix'] if record['IQR_prefix']>0 else None
  if domain=='positive':
   m=bound['mean_interval'];s=bound['sd_interval'];record['CV_interval']=[s[0]/m[1],s[1]/m[0]] if m[0]>0 else None
  if functional:
   tick=time.process_time()
   try:record['functionals']=evaluate(d,bound)
   except Exception as exc:record['functionals']=dict(status='UNRESOLVED',reason=repr(exc),formal_certification=False)
   record['functional_CPU_seconds']=time.process_time()-tick
 except Exception as exc:
  record.update(status='FAILED',reason=repr(exc),traceback=traceback.format_exc(),refinement_history=history)
  if prefix is not None:record.update(g=prefix.g,K=len(prefix.w),emitted_atom_count=len(prefix.w),seed_replay='Stable namespace and replicate ID reproduce the identical failure; no replacement/rejection draw.')
  if checkpoint is not None:record.update(prefix_checkpoint=str(checkpoint),prefix_checkpoint_sha256=sha(checkpoint))
 record['CPU_seconds']=time.process_time()-start
 write(path,serialize(record));return serialize(record)

def pilot():
 require_allocation();require_g1();rows=[]
 for domain in CONFIG['domains']:
  for i in range(CONFIG['pilot']['N_per_domain']):
   r=one(domain,'analytical-A','engineering-pilot',i,functional=True,pilot=True);rows.append(r)
   print(json.dumps(dict(purpose='TIMING_ONLY',domain=domain,replicate=i,status=r['status'],CPU_seconds=r['CPU_seconds'])),flush=True)
 base=sum(r['CPU_seconds']-r.get('functional_CPU_seconds',0) for r in rows)/len(rows)
 fcost=sum(r.get('functional_CPU_seconds',0) for r in rows)/len(rows)
 projected=4*(6144*base+768*fcost) # Explicit conservative reference-prior cost multiplier.
 result=dict(status='PASS' if projected<=14400 and all(r['status']!='FAILED' for r in rows) else 'UNRESOLVED',N_prior_timing=len(rows),N_scientific_R=0,mean_base_CPU_seconds=base,mean_functional_CPU_seconds=fcost,conservative_projected_bank_CPU_seconds=projected,allowed_bank_CPU_seconds=14400,projection_multiplier=4,not_pooled=True,failures=sum(r['status']=='FAILED' for r in rows),disk_bytes=disk_bytes(),note='Cost decision only; no prior or grid selection from favorable targets. Main N fixed before its outputs.')
 write('timing-pilot.json',result);print(json.dumps(result),flush=True)

def banks():
 allocation=require_allocation();require_g1();pilot_result=json.loads(safe_path('timing-pilot.json').read_text())
 if pilot_result['status']!='PASS':raise ScopeDenied('timing/resource gate unresolved; register bounded repair before expansion')
 lock=safe_path('BANK_LOCK.json')
 if not lock.exists():
  write(lock,dict(status='LOCKED',N_per_bank=512,banks=CONFIG['banks'],domains=CONFIG['domains'],priors=CONFIG['priors'],configuration_sha256=sha(SOURCE/'config.json'),source_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),source_files={p.name:sha(p) for p in SOURCE.glob('*.py')},functional_ids={f'{d}/{p}/{b}':sorted(functional_ids(d,p,b)) for d in CONFIG['domains'] for p in CONFIG['priors'] for b in CONFIG['banks']},timing_gate_sha256=sha(safe_path('timing-pilot.json'))))
 else:
  registered=json.loads(lock.read_text())
  if registered['configuration_sha256']!=sha(SOURCE/'config.json') or any(sha(SOURCE/p)!=h for p,h in registered['source_files'].items()):raise ScopeDenied('registered bank code/config changed; no silent continuation')
 charged=sum(r['CPU_seconds'] for r in ledger());start=time.process_time();done=0
 for domain in CONFIG['domains']:
  for prior in CONFIG['priors']:
   for bank in CONFIG['banks']:
    ids=functional_ids(domain,prior,bank)
    for i in range(CONFIG['populations_per_bank']):
     used=time.process_time()-start
     if used>=14400 or charged+used>=.9*allocation['CPU_seconds_cap']:raise ScopeDenied('prospective bank/reserve CPU stop; preserve all completed records, no automatic next stage')
     if done%32==0 and disk_bytes()>allocation['disk_cap_bytes']:raise ScopeDenied('private output storage cap reached')
     r=one(domain,prior,bank,i,functional=i in ids);done+=1
     if done%16==0:
      progress=dict(phase='prior-only-banks',completed_records=done,registered_records=6144,remaining_records=6144-done,last_id=r['id'],last_status=r['status'],elapsed_CPU_seconds=used,scientific_R=0,workers=1,heartbeat_UTC=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()))
      status(progress);print(json.dumps(progress),flush=True)
 status(dict(phase='prior-only-banks',completed_records=done,registered_records=6144,remaining_records=0,workers=0,scientific_R=0,status='COMPLETE',heartbeat_UTC=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())))
 write('BANKS_COMPLETE.json',dict(status='COMPLETE',N_prior_registered=6144,N_scientific_R=0,bank_lock_sha256=sha(lock),no_posterior_fits=True))
