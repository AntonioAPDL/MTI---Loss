"""Private paths, append-only accounting and frozen registration guards."""
import contextlib,fcntl,hashlib,json,os,resource,subprocess,time
from pathlib import Path
SOURCE=Path(__file__).resolve().parent;ROOT=SOURCE.parents[2]
DATA=Path('/data/muscat_data/jaguir26/mti_bayesian_population_runs')
OUT=Path(os.environ.get('MTI_B2_WORK',str(DATA/'stage_b2_posterior_tail_diagnosis_v1_20261220')))
CONFIG=json.loads((SOURCE/'config.json').read_text());REGISTRATION='3195ad6'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def safe(path):
 if OUT.parent!=DATA or not OUT.name.startswith('stage_b2_posterior_tail_diagnosis_v1_') or OUT.is_symlink() or OUT.resolve()!=OUT:raise ValueError('isolated B2 root required')
 p=Path(path);p=p if p.is_absolute() else OUT/p
 if OUT not in p.resolve().parents:raise ValueError('output outside B2 root')
 return p
def install(path,data):
 p=safe(path);p.parent.mkdir(parents=True,exist_ok=True)
 if p.exists():raise FileExistsError(p)
 tmp=p.with_name(p.name+'.part-'+str(os.getpid())+'-'+str(time.time_ns()))
 with tmp.open('xb') as f:f.write(data);f.flush();os.fsync(f.fileno())
 os.link(tmp,p);tmp.unlink()
 descriptor=os.open(p.parent,os.O_RDONLY|os.O_DIRECTORY)
 try:os.fsync(descriptor)
 finally:os.close(descriptor)
def write(path,obj):
 def scalar(value):
  if type(value).__module__.startswith('numpy') and hasattr(value,'item'):return value.item()
  raise TypeError('Unsupported JSON value: '+type(value).__name__)
 # Serialize completely before creating an output; invalid values cannot leave
 # a misleading truncated JSON receipt. Exclusive link prevents overwriting.
 encoded=(json.dumps(obj,indent=2,sort_keys=True,allow_nan=False,default=scalar)+'\n').encode()
 install(path,encoded)
def git(*args,cwd=ROOT):return subprocess.check_output(['git',*args],cwd=cwd,text=True).strip()
def ledger():
 p=OUT/'usage.jsonl';return [json.loads(s) for s in p.read_text().splitlines()] if p.exists() else []
def disk():return sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file() and not p.is_symlink())
def charge(label,seconds,**kw):
 if not 0<=seconds<1e9:raise ValueError('finite nonnegative CPU charge')
 with safe('ledger.lock').open('a') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX)
  with safe('usage.jsonl').open('a') as f:f.write(json.dumps(dict(label=label,CPU_seconds=seconds,UTC=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),**kw))+'\n')
def guards():
 for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:
  if os.environ.get(key)!='1':raise RuntimeError('explicit single-thread environment required')
 resource.setrlimit(resource.RLIMIT_CORE,(0,0))
 authority=json.loads((OUT/'AUTHOR_AUTHORIZATION.json').read_text())
 if authority['total_CPU_hours']!=16 or authority['engineering_CPU_hours']!=1 or authority['fresh_allocation'] is not True:raise RuntimeError('fresh B2 authorization absent')
 soft,hard=resource.getrlimit(resource.RLIMIT_AS);cap=CONFIG['budget']['RAM_per_worker_bytes'];resource.setrlimit(resource.RLIMIT_AS,(min(soft,cap) if soft>0 else cap,hard))
 if git('show',REGISTRATION+':research/bayesian_population/stage_b2_posterior_tail_diagnosis/config.json')!=(SOURCE/'config.json').read_text().strip():raise RuntimeError('changed registration')
 amendment=SOURCE/'AMENDMENT_01.json'
 if amendment.exists() and git('show','HEAD:research/bayesian_population/stage_b2_posterior_tail_diagnosis/AMENDMENT_01.json')!=amendment.read_text().strip():raise RuntimeError('uncommitted amendment')
 if sum(r['CPU_seconds'] for r in ledger())>=CONFIG['budget']['total_CPU_seconds']:raise RuntimeError('CPU budget exhausted')
 if disk()>CONFIG['budget']['disk_bytes']:raise RuntimeError('disk budget exhausted')
@contextlib.contextmanager
def accounting(label):
 guards();before=resource.getrusage(resource.RUSAGE_CHILDREN);start=time.process_time();wall=time.monotonic();failed=False
 try:yield
 except BaseException:failed=True;raise
 finally:
  after=resource.getrusage(resource.RUSAGE_CHILDREN)
  charge(label+'-'+str(time.time_ns()),time.process_time()-start+after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime,wall_seconds=time.monotonic()-wall,failed=failed,peak_RSS_KiB=max(after.ru_maxrss,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
def preservation(root=ROOT):
 import stat
 base=json.loads((OUT/'baseline.json').read_text());modes={x.split()[3]:x.split()[0] for x in git('ls-tree','-r','HEAD',cwd=root).splitlines()}
 for r in base['files']:
  p=root/r['path'];assert sha(p)==r['sha256'] and stat.S_IMODE(p.stat().st_mode)==r['mode'] and modes[r['path']]==r['git_mode'],r['path']
 changes=git('diff','--name-only',CONFIG['base'],cwd=root).splitlines()+git('ls-files','--others','--exclude-standard',cwd=root).splitlines()
 assert all(p.startswith(('research/bayesian_population/stage_b2_posterior_tail_diagnosis/','research/bayesian_population/evidence/stage_b2_posterior_tail_diagnosis_v1/')) for p in changes)
 return dict(status='PASS',protected_paths=len(base['files']),all_bytes_FS_and_Git_modes=True)
