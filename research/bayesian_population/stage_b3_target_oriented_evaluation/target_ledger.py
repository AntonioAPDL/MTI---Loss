"""Intended per-fit/target/estimator/claim statuses; original receipts retained."""
import gzip,json,re,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
if __package__:
 from .common import OUT,ROOT as WT
else:OUT=HERE;WT=OUT/'worktree';sys.path.insert(0,str(WT))
import numpy as np
from research.bayesian_population.stage_b3_target_oriented_evaluation.common import read,write,sha,encode,install,accounting,ledger,configuration
from research.bayesian_population.stage_b3_target_oriented_evaluation.study import load_fit,load_chain
if __package__:
 from .derived_analysis_correction_v3 import qualification,distribution_qualification
else:
 from derived_analysis_correction_v3 import qualification,distribution_qualification

def arrays_for(spec):
 arrays=load_fit(spec)
 if spec.get('continuation_root'):
  old=[load_chain(Path(spec['continuation_root'])/('chain-'+str(c)))[0] for c in range(4)];arrays={k:np.concatenate([np.asarray([r[k] for r in old]),v],axis=1) for k,v in arrays.items()}
 return arrays

def make():
 assert (OUT/'EXECUTION_COMPLETE.json').exists();assert read(OUT/'DERIVED_ANALYSIS_VALIDATED.json')['status']=='PASS';cfg=configuration();costs={};shared=[]
 for r in ledger():
  match=re.match(r'^B3-worker-(.+)-(scientific|core-recovery|T|sensitivity)-[0-9]+$',r['label'])
  if match:ident=match.group(1);costs[ident]=costs.get(ident,0)+r['CPU_seconds']
  elif r['label'].startswith('B3-hard-interruption-reservation-'):
   ident=r['label'].removeprefix('B3-hard-interruption-reservation-');costs[ident]=costs.get(ident,0)+r['CPU_seconds']
  else:shared.append(r)
 rows=[];fitrows=[];seen=set()
 for path in sorted((OUT/'fits').glob('*/identity.json')):
  ident=path.parent.name;identity=read(path);spec=identity['spec'];seen.add(ident);resultfile=path.with_name('result.json');base=dict(id=ident,phase=spec['phase'],domain=spec['domain'],oracle=spec.get('oracle',False),sensitivity=spec.get('sensitivity',False),source_commit=identity['source_commit'],config_SHA256=identity['config_SHA256'],data_SHA256=identity['data_SHA256'],identity_SHA256=sha(path),CPU_seconds_all_attempts=costs.get(ident,0),CPU_scope='Repeated attribute, not extra charge per target; canonical one-row-per-fit FIT_COSTS.json',N_requested=1,N_attempted=1,independent_dataset_count=0 if spec.get('oracle') or spec.get('sensitivity') or spec['phase']=='T' else 1)
  if not resultfile.exists():
   rows.append(dict(base,target='*',claim='All registered outputs',status='INVALID_OR_INCOMPLETE',N_qualified=0,N_unresolved=1,N_not_run=0,reason='No completed four-chain result; partial checkpoints and failed attempts retained'));fitrows.append(dict(base,completed=False));continue
  result=read(resultfile);q=qualification(result['qualification']);arrays=arrays_for(spec);base.update(stored_states_per_chain=arrays['raw'].shape[1],new_stored_states_per_chain=result['retained_per_chain'],result_path=str(resultfile),result_SHA256=sha(resultfile));fitrows.append(dict(base,completed=True,original_sampling_scope_status=result['status'],state_warning=q.get('state_warning'),severe_state_warning=q.get('severe_state_warning')))
  for r in q['rows']:
   r=dict(r)
   if r['kind']=='distribution':
    action=int(r['variable'][4]);target=r['variable'].split('_',1)[1];good,status,proof=distribution_qualification(q,target,arrays,action);r['status']=status;r['registered_median_robustness']=proof
   numerical_scope='Analytic component integrals + verified existing base-v quadrature, no residual-truncation error in RB expectation; ordinary floating checks, no outward universal certificate' if r['variable'].startswith('RB') else 'Same-population draws; conditional L1 remainder risk plus separate ordinary probability2e-12/moment1e-8 padding, no formal L2 certificate'
   rows.append(dict(base,target=r['variable'],estimator=r['kind'],claim=r.get('claim',r['kind']),status=r['status'],N_qualified=int(r['status'].startswith('QUALIFIED')),N_unresolved=int(not r['status'].startswith('QUALIFIED')),N_not_run=0,numerical_scope=numerical_scope,numerical_config=cfg['numerical'],evidence=r,source_of_derived_classification=str(OUT/'DERIVED_ANALYSIS_SOURCE_LOCK_V3.json')))
  for event in q['events']:
   rows.append(dict(base,target='action'+str(event['action']),estimator='Grouped genuine-population indicators',claim='Posterior joint-feasibility probability',status=event['status'],N_qualified=int(event['status'].startswith('QUALIFIED')),N_unresolved=int(not event['status'].startswith('QUALIFIED')),N_not_run=0,evidence=event))
 # Include every requested core ID even when never scheduled (resource stop).
 manifest=read(OUT/'SCIENTIFIC_MANIFEST.json')
 for spec in manifest['ids']:
  if spec['id'] not in seen:rows.append(dict(id=spec['id'],phase=spec['phase'],domain=spec['domain'],target='*',claim='All registered outputs',status='NOT_RUN_RESOURCE',N_requested=1,N_attempted=0,N_qualified=0,N_unresolved=0,N_not_run=1,source_commit=manifest['source_commit'],data_SHA256=manifest['data_hashes'][spec['id']],reason='No fitter identity/launch completed; requested ID retained'))
 # Rank claim separate from expectation, distribution quantile and event claims.
 for item in read(OUT/'SBC_VALIDATED.json')['per_ID']:
  for r in item.get('targets',[]):
   status='NUMERICAL_UNRESOLVED' if r.get('numerical_invalid') else 'SBC_RANK_AMBIGUOUS' if r['ambiguous'] else r['diagnostic_status'] if r['eligible'] else 'MIXING_UNRESOLVED'
   rows.append(dict(id=item['id'],phase='SBC',domain=item['domain'],target=r['target'],estimator='32 first-inner genuine draws with randomized ties/jitter',claim='Primary own-model SBC rank',status=status,N_requested=1,N_attempted=1,N_qualified=int(r['eligible'] and not r['ambiguous']),N_unresolved=int(not r['eligible'] or r['ambiguous']),N_not_run=0,evidence=r,source_commit=manifest['source_commit']))
 raw=b''.join((json.dumps(json.loads(encode(r)),sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode() for r in rows);compressed=gzip.compress(raw,mtime=0);assert gzip.decompress(compressed)==raw;install('VALIDATED_TARGET_LEDGER.jsonl.gz',compressed)
 write('FIT_COSTS.json',dict(rows=fitrows,worker_CPU_seconds=sum(costs.values()),shared_and_administrative_ledger_rows=shared,scope='Each worker attempt charged exactly once; row CPU repeated in target ledger is a join attribute, never independent cost/dataset. Full dataset counts64SBC+32ordinary;6paired oracles.'))
 write('TARGET_LEDGER_RECEIPT.json',dict(status='PASS',rows=len(rows),fits_with_identity=len(fitrows),all_requested_core_IDs_retained=set(r['id'] for r in manifest['ids'])<=set(r['id'] for r in rows),SHA256=sha(OUT/'VALIDATED_TARGET_LEDGER.jsonl.gz'),source_classification_lock_SHA256=sha(OUT/'DERIVED_ANALYSIS_SOURCE_LOCK_V3.json'),scope='Per-target statuses are not independent datasets. Original raw analysis and fits unchanged.'))
 print(json.dumps(dict(status='PASS',rows=len(rows),fits=len(fitrows))),flush=True)
if __name__=='__main__':
 with accounting('B3-machine-readable-target-claim-ledger'):make()
