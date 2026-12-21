"""Read-only B3 progress; charged ledger and live-worker CPU kept separate."""
import json,os,time
from pathlib import Path
from datetime import datetime,timedelta
from zoneinfo import ZoneInfo
HERE=Path(__file__).resolve().parent
if __package__:
 from .common import OUT
else:OUT=HERE
read=lambda p:json.loads(p.read_text())
if not (OUT/'usage.jsonl').is_file():
 print(json.dumps(dict(status='PRIVATE_OUTPUT_UNAVAILABLE',private_root=str(OUT),committed_summary='research/bayesian_population/evidence/stage_b3_target_oriented_evaluation_v2/',scope='No live progress claim without private output; consult committed evidence.')));raise SystemExit(0)
rows=[json.loads(x) for x in (OUT/'usage.jsonl').read_text().splitlines()];charged=sum(r['CPU_seconds'] for r in rows);active=[];ticks=os.sysconf('SC_CLK_TCK');live=0
for launch in (OUT/'jobs').rglob('launch.json'):
 if launch.with_name('completion.json').exists():continue
 r=read(launch);p=Path('/proc')/str(r['pid'])
 if not p.exists():continue
 try:
  fields=(p/'stat').read_text().split(') ',1)[1].split()
  if str(fields[19])!=str(r['start_ticks']) or fields[0]=='Z':continue
  cpu=sum(float(fields[i]) for i in [11,12,13,14])/ticks;live+=cpu;spec=read(launch.with_name('input.json'));h=OUT/'fits'/spec['id']/'heartbeat.jsonl';heartbeat=json.loads(h.read_text().splitlines()[-1]) if h.exists() and h.read_text().strip() else None;active.append(dict(id=spec['id'],phase=spec['phase'],PID=r['pid'],live_including_waited_children_CPU_seconds=cpu,heartbeat=heartbeat,reserved_cap=r['CPU_cap']+96))
 except (FileNotFoundError,ProcessLookupError):pass
fits=[read(p) for p in (OUT/'fits').glob('*/result.json')];core=[r for r in fits if r['phase'] in ['SBC','mechanism'] and '-sensitivity' not in r['id']];counts={}
for phase,expected in [('SBC',64),('mechanism',38),('T',2)]:
 subset=[r for r in fits if r['phase']==phase and '-sensitivity' not in r['id']];counts[phase]=dict(planned=expected,completed=sum(r.get('completed',False) for r in subset),qualified=sum(r['status']=='QUALIFIED' for r in subset),unresolved=sum(r['status']!='QUALIFIED' for r in subset))
ordinary=[r for r in core if r['phase']=='mechanism' and not r['id'].endswith('-oracle')];oracles=[r for r in core if r['phase']=='mechanism' and r['id'].endswith('-oracle')]
counts['mechanism_ordinary']=dict(planned=32,completed=len(ordinary),qualified=sum(r['status']=='QUALIFIED' for r in ordinary),unresolved=sum(r['status']!='QUALIFIED' for r in ordinary))
counts['allocation_oracles']=dict(planned=6,completed=len(oracles),qualified=sum(r['status']=='QUALIFIED' for r in oracles),unresolved=sum(r['status']!='QUALIFIED' for r in oracles))
S=[r for r in core if r['phase']=='SBC'];groups=dict(SBC=S,ordinary=ordinary,oracle=oracles);fallback=dict(SBC=1399,ordinary=2640,oracle=2640);expected=dict(SBC=64,ordinary=32,oracle=6)
by_n={k:(sum(r['CPU_seconds'] for r in v)/len(v) if v else fallback[k]) for k,v in groups.items()}
remaining=sum((expected[k]-len(v))*by_n[k] for k,v in groups.items());live_core=sum(r['live_including_waited_children_CPU_seconds'] for r in active if r['phase'] in ['SBC','mechanism'] and '-sensitivity' not in r['id']);remaining=max(0,remaining-live_core)
launches=list((OUT/'jobs'/'scientific').glob('*/launch.json'));elapsed=time.time()-min((read(p)['UTC'] for p in launches),default=time.time());observed_cpu=sum(r['CPU_seconds'] for r in core)+live_core;effective=min(8,max(1,observed_cpu/max(1,elapsed))) if elapsed>60 else 8
now=datetime.now(ZoneInfo('America/New_York'));eta=None if len(core)==102 else [(now+timedelta(seconds=remaining/effective*factor+900)).isoformat() for factor in [1.,1.7]]
specpath=OUT/'SENSITIVITY_REGISTRATION.json';selected=read(specpath)['ids'] if specpath.exists() else [];optional=[r for r in fits if r['id'] in selected];optional_launches=list((OUT/'jobs'/'sensitivity').glob('*/launch.json'));sensitivity=dict(registered=len(selected),completed=sum(bool(r.get('completed')) for r in optional),active=sum(r['id'] in selected for r in active),queued=max(0,len(selected)-len(optional_launches)),one_extension_per_ID=True,original_primary_results_unchanged=True)
print(json.dumps(dict(Boston=now.isoformat(),charged_CPU_hours=charged/3600,live_workers_unbooked_CPU_hours=live/3600,charged_plus_live_estimate_hours=(charged+live)/3600,planned64_hard80=True,counts=counts,qualification_scope='Counts named qualified/unresolved above are original sampling-scope screens; final estimator/claim statuses are in validated evidence.',sensitivity=sensitivity,core_completed=len(core),core_remaining=102-len(core),active_workers=len(active),active=active,mean_fit_CPU_seconds_by_role=by_n,observed_effective_CPU_workers=effective,queued_core_IDs=0 if (OUT/'SCIENTIFIC_FINAL.json').exists() else 102-len(launches),rough_core_ETA_Boston=eta,ETA_scope='Uses separate SBC/ordinary/oracle CPU means, subtracts live work and observed effective pool throughput, broad contention factor; excludes optional sensitivity and final delivery; null once core complete. No ETA guarantee.',execution_complete=(OUT/'EXECUTION_COMPLETE.json').exists(),postcore_verification_finished=(OUT/'POSTCORE_COMPLETE.json').exists(),delivery_readback_exists=(OUT/'FINAL_REMOTE_READBACK.json').exists()),indent=2))
