"""Stage-private durable output, versioning, resource accounting and guards."""
import contextlib,fcntl,hashlib,json,os,resource,subprocess,time
from pathlib import Path
SOURCE=Path(__file__).resolve().parent;ROOT=SOURCE.parents[2]
DATA=Path('/data/muscat_data/jaguir26/mti_bayesian_population_runs')
OUT=Path(os.environ.get('MTI_B3_WORK',str(DATA/'stage_b3_target_oriented_evaluation_v2_20261220')))
OLD=DATA/'stage_b2_posterior_tail_diagnosis_v1_20261220'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def git(*args,cwd=ROOT):return subprocess.check_output(['git',*args],cwd=cwd,text=True).strip()
def read(p):return json.loads(Path(p).read_text())
def configuration():return read(SOURCE/'config.json')
def safe(p):
 if OUT.parent!=DATA or not OUT.name.startswith('stage_b3_target_oriented_evaluation_v2_') or OUT.resolve()!=OUT:raise ValueError('isolated B3 root required')
 p=Path(p);p=p if p.is_absolute() else OUT/p
 if OUT not in p.resolve().parents:raise ValueError('outside new stage root')
 return p
def encode(x):
 def scalar(v):
  if type(v).__module__.startswith('numpy') and hasattr(v,'item'):return v.item()
  raise TypeError(type(v).__name__)
 return (json.dumps(x,indent=2,sort_keys=True,allow_nan=False,default=scalar)+'\n').encode()
def install(p,data):
 p=safe(p);p.parent.mkdir(parents=True,exist_ok=True);temp=p.with_name(p.name+'.part-'+str(os.getpid())+'-'+str(time.time_ns()))
 with temp.open('xb') as f:f.write(data);f.flush();os.fsync(f.fileno())
 try:os.link(temp,p)
 finally:temp.unlink()
 d=os.open(p.parent,os.O_RDONLY|os.O_DIRECTORY)
 try:os.fsync(d)
 finally:os.close(d)
def write(p,x):install(p,encode(x))
def ledger():
 with (OUT/'ledger.lock').open('a') as f:
  fcntl.flock(f,fcntl.LOCK_SH)
  return [json.loads(r) for r in (OUT/'usage.jsonl').read_text().splitlines()]
def charge(label,seconds,**kw):
 assert 0<=seconds<1e9
 with safe('ledger.lock').open('a') as f:
  fcntl.flock(f,fcntl.LOCK_EX)
  with safe('usage.jsonl').open('a') as g:g.write(json.dumps(dict(label=label,CPU_seconds=seconds,UTC=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),**kw))+'\n')
def disk():return sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file() and not p.is_symlink())
def guards(locked=False):
 for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:
  if os.environ.get(k)!='1':raise RuntimeError('single-thread numerical environment required')
 a=read(OUT/'AUTHOR_AUTHORIZATION.json');assert a['fresh_allocation'] and a['hard_CPU_seconds']==288000 and a['T_CPU_seconds']==14400
 resource.setrlimit(resource.RLIMIT_CORE,(0,0))
 if sum(r['CPU_seconds'] for r in ledger())>=80*3600:raise RuntimeError('80 CPU-hour ceiling')
 if disk()>12*1024**3:raise RuntimeError('private output disk ceiling')
 if locked:
  reg=read(OUT/'LOCKED_REGISTRATION.json');assert reg['config_SHA256']==sha(SOURCE/'config.json')
  assert git('show',reg['source_commit']+':'+str((SOURCE/'config.json').relative_to(ROOT)))==(SOURCE/'config.json').read_text().strip()
  assert git('diff','--quiet')==''
def sources():return {str(p.relative_to(ROOT)):sha(p) for p in SOURCE.rglob('*') if p.is_file() and '__pycache__' not in p.parts and 'artifacts' not in p.parts}
def preservation(root=ROOT):
 import stat
 base=read(OUT/'baseline.json');modes={r.split()[3]:r.split()[0] for r in git('ls-tree','-r','HEAD',cwd=root).splitlines()}
 for r in base['files']:
  p=Path(root)/r['path'];assert sha(p)==r['sha256'] and stat.S_IMODE(p.stat().st_mode)==r['mode'] and modes[r['path']]==r['git_mode'],r['path']
 changes=git('diff','--name-only',base['commit'],cwd=root).splitlines()+git('ls-files','--others','--exclude-standard',cwd=root).splitlines()
 assert all(p.startswith(('research/bayesian_population/stage_b3_target_oriented_evaluation/','research/bayesian_population/evidence/stage_b3_target_oriented_evaluation_v2/')) for p in changes)
 return dict(status='PASS',protected_paths=len(base['files']),all_bytes_and_modes=True)
@contextlib.contextmanager
def accounting(label):
 guards();start=time.process_time();before=resource.getrusage(resource.RUSAGE_CHILDREN);wall=time.monotonic();failed=False
 try:yield
 except BaseException:failed=True;raise
 finally:
  r=resource.getrusage(resource.RUSAGE_CHILDREN);charge(label+'-'+str(time.time_ns()),time.process_time()-start+r.ru_utime+r.ru_stime-before.ru_utime-before.ru_stime,wall_seconds=time.monotonic()-wall,failed=failed,peak_RSS_KiB=max(r.ru_maxrss,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
