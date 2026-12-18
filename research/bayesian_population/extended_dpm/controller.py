"""Local shared-server batch controller with reservation and hard CPU ceiling.

Only this controller owns its process groups. It never signals other work.
Run under tmux. A failed job is recorded and never silently restarted.
"""
import fcntl,json,os,signal,subprocess,sys,time,resource
import importlib.metadata
from pathlib import Path
from .worker import ROOT,OUT,config,source_map
from ..storage import write_json,sha
from ..comp_validation.resources import process_tree_usage


def records():
    p=OUT/'usage.jsonl';return [json.loads(s) for s in p.read_text().splitlines()] if p.exists() else []


def charge(row):
    with (OUT/'usage.jsonl').open('a') as f:f.write(json.dumps(row,sort_keys=True)+'\n');f.flush();os.fsync(f.fileno())


def physical_cpus():
    text=subprocess.check_output(['lscpu','-p=CPU,CORE,SOCKET'],text=True);seen=set();cpus=[];allowed=os.sched_getaffinity(0)
    for line in text.splitlines():
        if line.startswith('#'):continue
        cpu,core,socket=map(int,line.split(','))
        if cpu in allowed and (core,socket) not in seen:seen.add((core,socket));cpus.append(cpu)
    return cpus


def available():
    d={s.split(':')[0]:int(s.split()[1])*1024 for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith('MemAvailable:')}
    return next(iter(d.values()))


def scratch_size(root):
    """Sample current bytes while atomic checkpoint names are changing.

    A completed directory can replace its .working name between scandir/stat.
    Only ENOENT is transient; permission and I/O errors remain fatal.
    """
    def onerror(error):
        if not isinstance(error,FileNotFoundError):raise error
    total=0
    for directory,_,files in os.walk(root,onerror=onerror):
        for name in files:
            try:total+=(Path(directory)/name).stat().st_size
            except FileNotFoundError:continue
    return total


def batch(jobs,workers=16):
    c=config();cpus=physical_cpus();workers=min(workers,c['workers'],len(cpus));out=OUT/'jobs';out.mkdir(exist_ok=True)
    running={};pending=list(jobs);completed=[];t=time.monotonic();parent_cpu=time.process_time();lastsize=0;failure=False;peak_total=0
    env=os.environ.copy()
    for name in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:env[name]='1'
    env['MTI_BP_WORK']=str(OUT.parent);env['MTI_EDPM_WORK']=str(OUT)
    def stop_all():
        for pid,r in running.items():
            try:os.killpg(pid,signal.SIGTERM)
            except ProcessLookupError:pass
    try:
        while pending or running:
            used=sum(float(r['CPU_seconds']) for r in records())
            reserved=sum(r['reserve'] for r in running.values())
            if available()<c['available_memory_min_GiB']*1024**3:launch=False
            else:launch=os.getloadavg()[0]<c['load_pause']
            while pending and len(running)<workers and launch and not failure:
                busy={r['cpu'] for r in running.values()}
                position=next((i for i,j in enumerate(pending) if j.get('_requested_cpu') is None or j['_requested_cpu'] not in busy),None)
                if position is None:break
                job=dict(pending[position]);key=job.pop('_run_key',job['key']);requested_cpu=job.pop('_requested_cpu',None);path=out/(key+'.json');result=path.with_suffix('.result.json')
                if result.exists():
                    priorrows=[r for r in records() if r.get('key')==key]
                    if not priorrows or priorrows[-1]['exit_code']!=0:raise RuntimeError('unaccounted or failed previous job')
                    completed.append(key);pending.pop(position);continue
                if path.exists():raise RuntimeError('incomplete job: explicit reconciliation/resume required '+key)
                reserve=job.get('cpu_reserve',7200)
                if used+reserved+reserve+c['report_reserve_seconds']>c['cpu_cap_seconds']:raise RuntimeError('CPU reservation would exceed authorized budget')
                if requested_cpu is not None:
                    if requested_cpu not in cpus:raise RuntimeError('original checkpoint CPU is not available')
                    if requested_cpu in busy:break
                    cpu=requested_cpu
                else:cpu=next(x for x in cpus if x not in busy)
                job['affinity']=cpu;job['cpu_reserve']=reserve;write_json(path,job);log=(out/(key+'.log')).open('x')
                p=subprocess.Popen([sys.executable,'-m','research.bayesian_population.extended_dpm.worker',str(path)],cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
                running[p.pid]=dict(p=p,log=log,key=key,path=path,reserve=reserve,start=time.monotonic(),cpu=cpu,peak=0,active_cpu=0)
                reserved+=reserve;pending.pop(position)
            treeRSS=0;treeCPU=0
            for pid,r in list(running.items()):
                rss,cpu=process_tree_usage(pid);r['peak']=max(r['peak'],rss);r['active_cpu']=max(r['active_cpu'],cpu);treeRSS+=rss;treeCPU+=cpu
                if rss>c['worker_memory_MiB']*1024 or cpu>r['reserve']-2 or time.monotonic()-r['start']>max(3600,4*r['reserve']):
                    try:os.killpg(pid,signal.SIGTERM)
                    except ProcessLookupError:pass
                waited,status,ru=os.wait4(pid,os.WNOHANG)
                if waited:
                    rc=os.waitstatus_to_exitcode(status);r['p'].returncode=rc
                    r['log'].close();result=r['path'].with_suffix('.result.json')
                    resultdata=json.loads(result.read_text()) if result.exists() else {}
                    # wait4 retains actual child/awaited-descendant rusage even
                    # on exceptions or signals. Reservations remain in force
                    # until this authoritative accounting releases the job.
                    actual=max(r['active_cpu'],ru.ru_utime+ru.ru_stime)+.05
                    row=dict(key=r['key'],exit_code=rc,CPU_seconds=actual,measured_worker_CPU=resultdata.get('CPU_seconds'),reservation_seconds=r['reserve'],wall_seconds=time.monotonic()-r['start'],sampled_peak_tree_KiB=r['peak'],peak_RSS_KiB=resultdata.get('peak_RSS_KiB'),worker_cpu=r['cpu'],time_UTC=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),source_map=source_map())
                    charge(row);completed.append(r['key']);print(json.dumps({k:v for k,v in row.items() if k!='source_map'}),flush=True);del running[pid]
                    if rc:failure=True
            peak_total=max(peak_total,treeRSS)
            if used+treeCPU+c['report_reserve_seconds']>=c['cpu_cap_seconds'] or treeRSS>c['tree_memory_MiB']*1024:raise RuntimeError('aggregate resource ceiling reached')
            if time.monotonic()-lastsize>60:
                lastsize=time.monotonic();size=scratch_size(OUT)
                if size>c['scratch_GiB']*1024**3:raise RuntimeError('scratch ceiling reached')
            if failure and not running:raise RuntimeError('failed jobs preserved; inspect before continuation')
            if pending or running:time.sleep(.5)
    except BaseException:
        stop_all()
        for r in running.values():
            try:r['p'].wait(timeout=5)
            except subprocess.TimeoutExpired:os.killpg(r['p'].pid,signal.SIGKILL);r['p'].wait()
            r['log'].close();charge(dict(key=r['key'],exit_code=r['p'].returncode,CPU_seconds=r['reserve'],wall_seconds=time.monotonic()-r['start'],reason='controller interruption; full reservation charged'))
        raise
    finally:
        charge(dict(key='controller-overhead',exit_code=0,CPU_seconds=time.process_time()-parent_cpu+.05,wall_seconds=time.monotonic()-t,sampled_peak_total_tree_KiB=peak_total))
    return dict(jobs=completed,workers=workers,wall_seconds=time.monotonic()-t)


def chain_jobs(draws=8000,K=20,phase='diagnosis',samplers=None):
    c=config();jobs=[]
    for fixture in c['fixtures']:
        for prior in c['priors']:
            for sampler in samplers or c['samplers']:
                for chain in range(4):
                    key=f'{phase}-{fixture}-{prior}-{sampler}-K{K}-c{chain}'
                    jobs.append(dict(key=key,kind='chain',fixture=fixture,prior=prior,sampler=sampler,chain=chain,draws=draws,K=K,phase=phase,cpu_reserve=10800 if sampler!='blocked' else 1800))
    return jobs


def diagnostic_jobs(draws=8000,K=20,phase='diagnosis',samplers=None):
    jobs=chain_jobs(draws,K,phase,samplers);groups={}
    for j in jobs:
        group=j['key'].rsplit('-c',1)[0];groups.setdefault(group,[]).append(j['key'])
    output=[]
    for group,keys in groups.items():
        prototype=next(j for j in jobs if j['key']==keys[0])
        for B in config()['checkpoints']:
            if B>draws:continue
            output.append(dict(kind='diagnose',key=group+f'-B{B}',chain_keys=keys,fixture=prototype['fixture'],prior=prototype['prior'],sampler=prototype['sampler'],draws=B,K=K,cpu_reserve=300))
    return output


def main():
    OUT.mkdir(exist_ok=True,parents=True);lock=(OUT/'controller.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    pinned={}
    for line in (ROOT/'research/bayesian_population/requirements.lock').read_text().splitlines():
        if '==' in line and not line.startswith('#'):
            name,version=line.split('==');actual=importlib.metadata.version(name)
            if actual!=version:raise RuntimeError(f'locked dependency mismatch: {name} expected{version} got{actual}')
            pinned[name]=actual
    if sys.version_info[:2]!=(3,11):raise RuntimeError('registered Python3.11 required')
    rversion=subprocess.check_output(['Rscript','-e','cat(as.character(getRversion()),"/",as.character(packageVersion("posterior")))'],text=True).strip()
    if rversion!='4.5.3 / 1.7.0':raise RuntimeError('registered R/posterior mismatch: '+rversion)
    write_json(OUT/'runtime-lock.json',dict(Python=sys.version,packages=pinned,R_posterior=rversion,compiler=subprocess.check_output(['g++','--version'],text=True).splitlines()[0],worker_threads=1))
    stage=sys.argv[1]
    if stage=='audit':
        jobs=[dict(kind='prior',key='prior',cpu_reserve=300)]+[dict(kind='reproduce',fixture=f,key='reproduce-'+f,cpu_reserve=300) for f in config()['fixtures']]
        print(batch(jobs,4))
    elif stage=='audit-original':print(batch([dict(kind='reproduce-original',key='reproduce-original',cpu_reserve=300)],1))
    elif stage in ['scaling','scaling-long','scaling-final']:
        rows=[]
        for workers in [1,4,16]:
            jobs=[dict(kind='benchmark',key=f'{stage}-w{workers}-r{r}',replicate=r,sweeps=25 if stage=='scaling' else 1000,cpu_reserve=300) for r in range(16)]
            rows.append(batch(jobs,workers))
        hashes=[[json.loads((OUT/f'jobs/{stage}-w{w}-r{r}.result.json').read_text())['result']['state_sha256'] for r in range(16)] for w in [1,4,16]]
        if not hashes[0]==hashes[1]==hashes[2]:raise RuntimeError('parallel stream identity failed')
        write_json(OUT/(stage+'.json'),dict(rows=rows,bitwise_identical=True,exclusive_allocation=False))
    elif stage=='chains':print(batch(chain_jobs(),16))
    elif stage=='diagnostics':print(batch(diagnostic_jobs(),4))
    elif stage=='unit-qualification':
        from .unit_diagnostics import run
        run()
    elif stage=='chains-K40':print(batch(chain_jobs(K=40,samplers=['blocked']),16))
    elif stage=='diagnostics-K40':print(batch(diagnostic_jobs(K=40,samplers=['blocked']),4))
    elif stage=='extensions':
        jobs=[];eligible=[]
        for p in sorted((OUT/'diagnostics').glob('*B8000/summary.json')):
            r=json.loads(p.read_text())
            estimable=all(all(v[k] is not None for k in ['rhat','ess_bulk','ess_tail']) for v in r['variables'])
            if not r['passed'] and estimable and r['maximum_Rhat']<=1.03 and r['minimum_ESS']>=200:
                eligible.append(p.parent.name)
                group=r['job'];base=chain_jobs(16000,group['K'],samplers=[group['sampler']])
                for j in base:
                    if j['fixture']==group['fixture'] and j['prior']==group['prior']:
                        j['_run_key']=j['key']+'-extend16000';j['cpu_reserve']=10800
                        original=json.loads((OUT/'chains'/j['key']/'identity.json').read_text())
                        j['_requested_cpu']=original['job']['affinity'];jobs.append(j)
        write_json(OUT/'extension-plan.json',dict(eligible=eligible,jobs=jobs,rule='registered maxRhat<=1.03/minESS>=200 at8000; no threshold relaxation'))
        print(batch(jobs,16))
        diagnostics=[]
        for name in eligible:
            previous=json.loads((OUT/'diagnostics'/name/'summary.json').read_text())['job']
            previous=dict(previous,key=name.replace('B8000','B16000'),draws=16000)
            diagnostics.append(previous)
        print(batch(diagnostics,4))
    elif stage=='plan':print(json.dumps(chain_jobs(),indent=2))
    else:raise ValueError('unknown stage')


if __name__=='__main__':main()
