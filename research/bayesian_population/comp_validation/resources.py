"""Serial subprocess governor with aggregate child CPU and wall limits."""
import hashlib,json,os,resource,subprocess,sys,time
from pathlib import Path
from ..native import workdir
from ..storage import write_json

ROOT=Path(__file__).resolve().parents[3]

def config():
    return json.loads((ROOT/'research/bayesian_population/computational-validation-v1.json').read_text())

def directory():
    p=workdir()/'cv1';p.mkdir(parents=True,exist_ok=True);return p

def run(stage):
    c=config();w=directory();ledger=w/'usage.jsonl'
    rows=[json.loads(s) for s in ledger.read_text().splitlines()] if ledger.exists() else []
    used=sum(r['cpu_seconds'] for r in rows)
    if used>=c['cpu_cap_seconds']:raise RuntimeError('aggregate CPU budget exhausted')
    if used>=c['checkpoint_cpu_seconds'] and not (w/'GO_NO_GO.json').exists():
        raise RuntimeError('written measured checkpoint required before further runs')
    if shutil_size(w)>c['max_scratch_GiB']*1024**3:raise RuntimeError('scratch cap exceeded')
    limit=min(c['invocation_cpu_seconds'],int(c['cpu_cap_seconds']-used))
    def limits():
        resource.setrlimit(resource.RLIMIT_CPU,(limit,limit+1))
        resource.setrlimit(resource.RLIMIT_AS,(c['max_RSS_MiB']*1024**2,)*2)
        os.setsid()
    env=os.environ.copy()
    for name in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:env[name]='1'
    root=ROOT/'research/bayesian_population'
    source_map={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(root.rglob('*')) if p.is_file() and p.suffix in ('.py','.cpp','.R','.json') and 'evidence' not in p.parts}
    write_json(w/(stage+'-provenance.json'),dict(commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),source_hashes=source_map,config=c,python=sys.version,threads=1))
    before=resource.getrusage(resource.RUSAGE_CHILDREN);start=time.monotonic()
    with (w/(stage+'.log')).open('x') as log:
        p=subprocess.Popen([sys.executable,'-m','research.bayesian_population.comp_validation.runner',stage,'--worker'],cwd=ROOT,env=env,preexec_fn=limits,stdout=log,stderr=subprocess.STDOUT)
        try:rc=p.wait(timeout=c['invocation_wall_seconds'])
        except subprocess.TimeoutExpired:
            import signal
            os.killpg(p.pid,signal.SIGTERM)
            try:p.wait(timeout=5)
            except subprocess.TimeoutExpired:os.killpg(p.pid,signal.SIGKILL);p.wait()
            rc=124
    after=resource.getrusage(resource.RUSAGE_CHILDREN)
    record=dict(stage=stage,exit_code=rc,wall_seconds=time.monotonic()-start,
                cpu_seconds=after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime,
                peak_child_KiB=after.ru_maxrss)
    with ledger.open('a') as f:f.write(json.dumps(record,sort_keys=True)+'\n');f.flush();os.fsync(f.fileno())
    print(record,flush=True)
    if rc:raise RuntimeError('bounded stage failed; preserve log: '+stage)

def shutil_size(root):return sum(p.stat().st_size for p in root.rglob('*') if p.is_file())
