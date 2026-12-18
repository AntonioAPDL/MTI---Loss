"""Serial subprocess governor with aggregate child CPU and wall limits."""
import hashlib,json,os,resource,subprocess,sys,time
from pathlib import Path
from ..native import workdir
from ..storage import write_json

ROOT=Path(__file__).resolve().parents[3]

def config():
    return json.loads((ROOT/'research/bayesian_population/population-validation-v2.json').read_text())

def inputs():return Path(os.environ.get('MTI_BP_INPUTS',str(workdir()))).resolve()

def directory():
    p=workdir()/'pv2';p.mkdir(parents=True,exist_ok=True);return p

def run(stage):
    c=config();w=directory();ledger=w/'usage.jsonl'
    rows=[json.loads(s) for s in ledger.read_text().splitlines()] if ledger.exists() else []
    used=sum(r['cpu_seconds'] for r in rows)
    if used>=c['cpu_cap_seconds']:raise RuntimeError('aggregate CPU budget exhausted')
    if used>=c['checkpoint_cpu_seconds'] and not (w/'GO_NO_GO.json').exists():
        raise RuntimeError('written measured checkpoint required before further runs')
    if used>=c['checkpoint_cpu_seconds'] and not json.loads((w/'GO_NO_GO.json').read_text()).get('decision','').startswith('GO '):
        raise RuntimeError('checkpoint does not authorize expansion')
    if shutil_size(w)>c['max_scratch_GiB']*1024**3:raise RuntimeError('scratch cap exceeded')
    limit=min(c['invocation_cpu_seconds'],int(c['cpu_cap_seconds']-used))
    if limit<1:raise RuntimeError('insufficient aggregate budget for another invocation')
    def limits():
        resource.setrlimit(resource.RLIMIT_CPU,(limit,limit+1))
        # ASan reserves a large virtual shadow; physical RSS is monitored below.
        if stage!='sanitizers':resource.setrlimit(resource.RLIMIT_AS,(c['max_RSS_MiB']*1024**2,)*2)
        os.setsid()
    env=os.environ.copy()
    for name in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:env[name]='1'
    root=ROOT/'research/bayesian_population'
    source_map={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(root.rglob('*')) if p.is_file() and p.suffix in ('.py','.cpp','.R','.json') and 'evidence' not in p.parts}
    write_json(w/(stage+'-provenance.json'),dict(commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),source_hashes=source_map,config=c,python=sys.version,threads=1))
    before=resource.getrusage(resource.RUSAGE_CHILDREN);start=time.monotonic();peak_tree=0
    with (w/(stage+'.log')).open('x') as log:
        p=subprocess.Popen([sys.executable,'-m','research.bayesian_population.population_validation_v2.runner',stage,'--worker'],cwd=ROOT,env=env,preexec_fn=limits,stdout=log,stderr=subprocess.STDOUT)
        try:
            while True:
                elapsed=time.monotonic()-start
                if elapsed>=c['invocation_wall_seconds']:raise subprocess.TimeoutExpired(p.args,elapsed)
                rss,active_cpu=process_tree_usage(p.pid);peak_tree=max(peak_tree,rss)
                if rss>c['max_RSS_MiB']*1024 or active_cpu>=max(1,limit-3):raise subprocess.TimeoutExpired(p.args,elapsed)
                if shutil_size(w)>c['max_scratch_GiB']*1024**3:raise subprocess.TimeoutExpired(p.args,elapsed)
                try:rc=p.wait(timeout=min(.5,c['invocation_wall_seconds']-elapsed));break
                except subprocess.TimeoutExpired:continue
        except subprocess.TimeoutExpired:
            import signal
            os.killpg(p.pid,signal.SIGTERM)
            try:p.wait(timeout=5)
            except subprocess.TimeoutExpired:os.killpg(p.pid,signal.SIGKILL);p.wait()
            rc=124
    after=resource.getrusage(resource.RUSAGE_CHILDREN)
    record=dict(stage=stage,exit_code=rc,wall_seconds=time.monotonic()-start,
                cpu_seconds=after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime,
                peak_child_KiB=after.ru_maxrss,sampled_peak_process_tree_KiB=peak_tree)
    with ledger.open('a') as f:f.write(json.dumps(record,sort_keys=True)+'\n');f.flush();os.fsync(f.fileno())
    print(record,flush=True)
    if rc:raise RuntimeError('bounded stage failed; preserve log: '+stage)

def shutil_size(root):return sum(p.stat().st_size for p in root.rglob('*') if p.is_file())


def process_tree_rss(pid):
    try:
        status=Path(f'/proc/{pid}/status').read_text().splitlines()
        own=sum(int(line.split()[1]) for line in status if line.startswith('VmRSS:'))
        children=Path(f'/proc/{pid}/task/{pid}/children').read_text().split()
        return own+sum(process_tree_rss(int(child)) for child in children)
    except (FileNotFoundError,ProcessLookupError):return 0


def process_tree_usage(pid):
    try:
        status=Path(f'/proc/{pid}/status').read_text().splitlines()
        rss=sum(int(line.split()[1]) for line in status if line.startswith('VmRSS:'))
        stat=Path(f'/proc/{pid}/stat').read_text().rsplit(')',1)[1].split()
        cpu=sum(float(stat[j]) for j in [11,12,13,14])/os.sysconf('SC_CLK_TCK')
        children=Path(f'/proc/{pid}/task/{pid}/children').read_text().split()
        for child in children:
            r,c=process_tree_usage(int(child));rss+=r;cpu+=c
        return rss,cpu
    except (FileNotFoundError,ProcessLookupError):return 0,0.
