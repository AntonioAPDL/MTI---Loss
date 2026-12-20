"""Isolated append-only paths and enforced serial resource accounting."""
import contextlib,fcntl,hashlib,json,math,os,resource,time
from pathlib import Path

SOURCE=Path(__file__).resolve().parent
ROOT=SOURCE.parents[2]
DATA=Path('/data/muscat_data/jaguir26/mti_bayesian_population_runs')
OUT=Path(os.environ.get('MTI_B1R_WORK',str(DATA/'stage_b1r_prior_refinement_v1_20261220')))
OLD=DATA/'stage_b1_prior_qualification_v1_20261218'
CONFIG=json.loads((SOURCE/'config.json').read_text())

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def safe(p):
 if OUT.parent!=DATA or not OUT.name.startswith('stage_b1r_prior_refinement_v1_') or OUT.is_symlink() or OUT.resolve()!=OUT:
  raise ValueError('fresh direct B.1R data root required')
 p=Path(p);p=p if p.is_absolute() else OUT/p
 if OUT not in p.resolve().parents:raise ValueError('output escapes B.1R root')
 return p
def write(p,value):
 p=safe(p);p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x') as f:json.dump(value,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
def ledger():
 p=safe('usage.jsonl');return [json.loads(s) for s in p.read_text().splitlines()] if p.exists() else []
def disk():
 return sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file() and not p.is_symlink())
def charge(label,seconds,**extra):
 if seconds<0 or not math.isfinite(seconds):raise ValueError('valid charge')
 with safe('ledger.lock').open('a') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX)
  with safe('usage.jsonl').open('a') as f:f.write(json.dumps(dict(label=label,CPU_seconds=seconds,UTC=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),**extra))+'\n')
def require_budget(reserve=True):
 allocation=json.loads(safe('allocation.json').read_text())
 assert allocation['author_reply']=='Authorize this bounded serial B.1R allocation'
 assert allocation['CPU_seconds']==14400 and allocation['workers']==1
 for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:
  if os.environ.get(key)!='1':raise RuntimeError('one numerical thread must be explicit: '+key)
 cap=allocation['RAM_bytes'];soft,hard=resource.getrlimit(resource.RLIMIT_AS)
 resource.setrlimit(resource.RLIMIT_AS,(min(soft,cap) if soft>0 else cap,hard))
 if sum(x['CPU_seconds'] for x in ledger())>14400*(.9 if reserve else 1):raise RuntimeError('CPU ceiling/reserve exhausted')
 if disk()>allocation['disk_bytes']:raise RuntimeError('private disk ceiling exhausted')
@contextlib.contextmanager
def accounting(label,reserve=True):
 require_budget(reserve);before=resource.getrusage(resource.RUSAGE_CHILDREN);start=time.process_time();wall=time.monotonic();failed=False
 try:yield
 except BaseException:failed=True;raise
 finally:
  after=resource.getrusage(resource.RUSAGE_CHILDREN)
  charge(label+'-'+str(time.time_ns()),time.process_time()-start+after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime,
   failed=failed,wall_seconds=time.monotonic()-wall,peak_RSS_KiB=max(after.ru_maxrss,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
def git(*args,cwd=ROOT):
 import subprocess
 return subprocess.check_output(['git',*args],cwd=cwd,text=True).strip()
def require_registration():
 if git('show','d96ecb1:research/bayesian_population/stage_b1r_prior_refinement/config.json')!= (SOURCE/'config.json').read_text().strip():
  raise RuntimeError('registration changed; amendment required')
def require_checks():
 p=safe('ENGINEERING_PASS.json')
 if not p.exists():raise RuntimeError('engineering gate absent')
 r=json.loads(p.read_text())
 for name,h in r['source_files'].items():
  if sha(SOURCE/name)!=h:raise RuntimeError('tested core changed: '+name)
