"""Stage-specific immutable outputs and aggregate CPU accounting."""
import os,json,time,resource,fcntl
from pathlib import Path
from contextlib import contextmanager
from datetime import datetime,timezone
from ..storage import sha,write_json,seal,verify
ROOT=Path(__file__).resolve().parents[3]
WORK=Path(os.environ.get('MTI_BP_WORK','/data/muscat_data/jaguir26/mti_bayesian_population_runs'))
OLD=WORK/'edpm1'
OUT=Path(os.environ.get('MTI_MINIMAX_WORK',str(WORK/'minimax_followup_v1')))
CAP=32*3600
def ledger():
 p=OUT/'usage.jsonl'
 return [json.loads(s) for s in p.read_text().splitlines()] if p.exists() else []
def charge(key,seconds,**extra):
 OUT.mkdir(parents=True,exist_ok=True)
 with (OUT/'ledger.lock').open('a') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX)
  if any(r['key']==key for r in ledger()):raise RuntimeError('duplicate charge: '+key)
  if sum(r['CPU_seconds'] for r in ledger())+seconds>CAP:raise RuntimeError('CPU budget exhausted')
  with (OUT/'usage.jsonl').open('a') as f:f.write(json.dumps(dict(key=key,CPU_seconds=seconds,UTC=datetime.now(timezone.utc).isoformat(),**extra),sort_keys=True)+'\n')
@contextmanager
def accounting(key):
 start=time.process_time();before=resource.getrusage(resource.RUSAGE_CHILDREN);failed=False
 try:yield
 except BaseException:
  failed=True;raise
 finally:
  after=resource.getrusage(resource.RUSAGE_CHILDREN)
  charge(key,time.process_time()-start+after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime,failed=failed,peak_RSS_KiB=max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,after.ru_maxrss),includes_child_peak=True)
