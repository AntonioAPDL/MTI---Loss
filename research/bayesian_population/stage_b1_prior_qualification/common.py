"""Isolated paths, immutable records, scope and charged resource guards."""
import contextlib, fcntl, hashlib, json, math, os, resource, time
from pathlib import Path

ROOT=Path(__file__).resolve().parents[3]
SOURCE=Path(__file__).resolve().parent
DATA=Path('/data/muscat_data/jaguir26/mti_bayesian_population_runs')
OUT=Path(os.environ.get('MTI_B1_WORK',str(DATA/'stage_b1_prior_qualification_v1_20261218')))
CONFIG=json.loads((SOURCE/'config.json').read_text())

class ScopeDenied(RuntimeError):pass

def sha(path):
 return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def safe_root(path=OUT):
 p=Path(path)
 if not p.is_absolute() or p.parent!=DATA or not p.name.startswith('stage_b1_prior_qualification_v1_') or p.is_symlink() or p.resolve()!=p:
  raise ScopeDenied('fresh B.1 root directly under declared data root required; no symlink/old namespace')
 return p

def safe_path(path):
 root=safe_root();p=Path(path)
 if not p.is_absolute():p=root/p
 resolved=p.resolve()
 if resolved!=root and root not in resolved.parents:raise ScopeDenied('output escapes B.1 root')
 return p

def write(path,value):
 p=safe_path(path);p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x') as f:json.dump(value,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')

def status(value):
 p=safe_path('STATUS.json');p.parent.mkdir(parents=True,exist_ok=True)
 tmp=p.with_suffix('.part');tmp.write_text(json.dumps(value,indent=2,sort_keys=True,allow_nan=False)+'\n');os.replace(tmp,p)

def ledger():
 p=safe_path('usage.jsonl');return [json.loads(x) for x in p.read_text().splitlines()] if p.exists() else []

def charge(label,seconds,**extra):
 if not math.isfinite(seconds) or seconds<0:raise ValueError('finite CPU seconds')
 safe_root().mkdir(parents=True,exist_ok=True)
 with safe_path('ledger.lock').open('a') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX)
  if sum(r['CPU_seconds'] for r in ledger())+seconds>28800:raise ScopeDenied('aggregate CPU ceiling exhausted')
  with safe_path('usage.jsonl').open('a') as f:f.write(json.dumps(dict(label=label,CPU_seconds=seconds,UTC=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),**extra),allow_nan=False)+'\n')

@contextlib.contextmanager
def accounting(label):
 before=resource.getrusage(resource.RUSAGE_CHILDREN);start=time.process_time();wall=time.monotonic();failed=False
 try:yield
 except BaseException:failed=True;raise
 finally:
  after=resource.getrusage(resource.RUSAGE_CHILDREN)
  charge(label+'-'+str(time.time_ns()),time.process_time()-start+after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime,failed=failed,wall_seconds=time.monotonic()-wall,peak_RSS_KiB=max(after.ru_maxrss,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))

def require_allocation():
 p=safe_path('allocation.json')
 if not p.exists():raise ScopeDenied('B.1 prior simulation NOT RUN: explicit host/allocation receipt absent')
 a=json.loads(p.read_text())
 if a.get('prior_only_authorized') is not True or a.get('workers')!=1 or a.get('CPU_seconds_cap',0)>28800 or a.get('CPU_seconds_cap',0)<=0 or a.get('disk_cap_bytes',0)>1073741824 or not a.get('author_reply'):
  raise ScopeDenied('invalid prior-only serial allocation')
 if sum(r['CPU_seconds'] for r in ledger())>=.9*a['CPU_seconds_cap']:raise ScopeDenied('10% finalization reserve reached')
 return a

def require_g1():
 p=safe_path('G1.json')
 if not p.exists() or json.loads(p.read_text()).get('status')!='PASS':raise ScopeDenied('G1 mathematics/generator fixture gate absent or not PASS')
 g=json.loads(p.read_text())
 if not g.get('source_files') or any(sha(SOURCE/name)!=h for name,h in g['source_files'].items()):raise ScopeDenied('G1 tested source changed or source lock absent')

def disk_bytes():
 return sum(p.stat().st_size for p in safe_root().rglob('*') if p.is_file() and not p.is_symlink())

def seed_words(domain,prior,bank,replicate,purpose):
 key='|'.join(map(str,[CONFIG['master_seed'],domain,prior,bank,replicate,purpose]))
 return list(int.from_bytes(hashlib.sha256(key.encode()).digest()[j:j+4],'little') for j in range(0,32,4))
