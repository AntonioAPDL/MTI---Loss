"""Separate manuscript-only evidence and conservative CPU accounting."""
import os,json,time,resource,fcntl,math
from pathlib import Path
from contextlib import contextmanager
ROOT=Path(__file__).resolve().parents[2]
OUT=Path(os.environ.get('MTI_STAGE_A_WORK','/data/muscat_data/jaguir26/mti_bayesian_population_runs/manuscript_stage_a_20261218'))
CAP=7200
def write(path,value):
 path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
 if path.exists():raise RuntimeError('immutable record exists: '+str(path))
 path.write_text(json.dumps(value,indent=2,sort_keys=True,allow_nan=False)+'\n')
def ledger():
 p=OUT/'usage.jsonl';return [json.loads(s) for s in p.read_text().splitlines()] if p.exists() else []
def charge(label,seconds,**details):
 if not math.isfinite(seconds) or seconds<0:raise ValueError('finite nonnegative CPU charge')
 OUT.mkdir(parents=True,exist_ok=True)
 with (OUT/'ledger.lock').open('a') as f:
  fcntl.flock(f,fcntl.LOCK_EX);rows=ledger()
  if any(x['label']==label for x in rows) or sum(x['CPU_seconds'] for x in rows)+seconds>CAP:raise RuntimeError('duplicate label or engineering budget exceeded')
  with (OUT/'usage.jsonl').open('a') as p:p.write(json.dumps(dict(label=label,CPU_seconds=seconds,UTC=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),**details),sort_keys=True)+'\n')
@contextmanager
def accounting(label):
 if sum(x['CPU_seconds'] for x in ledger())>=CAP:raise RuntimeError('engineering cap exhausted')
 start=time.process_time();before=resource.getrusage(resource.RUSAGE_CHILDREN);wall=time.monotonic();failed=False
 try:yield
 except BaseException:failed=True;raise
 finally:
  after=resource.getrusage(resource.RUSAGE_CHILDREN)
  charge(label+'-'+str(time.time_ns()),time.process_time()-start+after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime,failed=failed,wall_seconds=time.monotonic()-wall,peak_RSS_KiB=max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,after.ru_maxrss))
