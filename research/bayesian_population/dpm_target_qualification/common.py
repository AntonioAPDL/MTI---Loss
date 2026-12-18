"""Separate engineering ledger; no inherited scientific allocation."""
import json,os,time,resource,fcntl,math
from pathlib import Path
from contextlib import contextmanager
from datetime import datetime,timezone
from ..storage import sha,write_json
ROOT=Path(__file__).resolve().parents[3]
WORK=Path(os.environ.get('MTI_BP_WORK','/data/muscat_data/jaguir26/mti_bayesian_population_runs'))
OUT=Path(os.environ.get('MTI_TARGET_WORK',str(WORK/'dpm_target_qualification_v1')))
CAP=2*3600

def ledger():
 p=OUT/'usage.jsonl';return [json.loads(s) for s in p.read_text().splitlines()] if p.exists() else []
def charge(key,seconds,**details):
 if not math.isfinite(seconds) or seconds<0:raise ValueError('finite nonnegative charge required')
 OUT.mkdir(parents=True,exist_ok=True)
 with (OUT/'ledger.lock').open('a') as f:
  fcntl.flock(f,fcntl.LOCK_EX);rows=ledger()
  if any(r['key']==key for r in rows):raise RuntimeError('duplicate charge')
  if sum(r['CPU_seconds'] for r in rows)+seconds>CAP:raise RuntimeError('engineering cap exceeded')
  with (OUT/'usage.jsonl').open('a') as log:log.write(json.dumps(dict(key=key,CPU_seconds=seconds,UTC=datetime.now(timezone.utc).isoformat(),**details),sort_keys=True)+'\n')
@contextmanager
def accounting(name):
 start=time.process_time();wall=time.monotonic();before=resource.getrusage(resource.RUSAGE_CHILDREN);failed=False
 try:yield
 except BaseException:failed=True;raise
 finally:
  after=resource.getrusage(resource.RUSAGE_CHILDREN)
  charge(name+'-'+str(time.time_ns()),time.process_time()-start+after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime,failed=failed,wall_seconds=time.monotonic()-wall,peak_RSS_KiB=max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,after.ru_maxrss))
