"""Immutable deterministic draw blocks; parallel execution requires allocation."""
from functools import lru_cache
import hashlib,json,os,resource,time
from pathlib import Path
import numpy as np
from ..storage import seal,verify,write_json,sha,canonical
from .native import path,identity,build
from .runner import draw
from .resources import config,directory


def sources():
    root=Path(__file__).resolve().parents[1]
    return {str(p.relative_to(root)):sha(p) for p in sorted(root.rglob('*')) if p.is_file() and p.suffix in ('.py','.cpp','.R')}


def schedule(fixture,fit_hash,draws,chunk=64):
    if not isinstance(chunk,int) or chunk<1 or draws<1:raise ValueError('positive size required')
    return [dict(fixture=fixture,fit_sha256=fit_hash,start=i,stop=min(i+chunk,draws),key=f'{fixture}-{fit_hash[:12]}-{i:06}-{min(i+chunk,draws):06}') for i in range(0,draws,chunk)]


@lru_cache(maxsize=2)
def load_fit(path,digest):
    if sha(path)!=digest:raise RuntimeError('changed fit input')
    loaded=np.load(path);z={k:loaded[k] for k in loaded.files}
    for a in z.values():a.flags.writeable=False
    return z


def execute(job,fit_path,domain,output,etas,resume=False):
    p=Path(fit_path)
    if sha(p)!=job['fit_sha256']:raise RuntimeError('changed fit input')
    root=Path(output);root.mkdir(parents=True,exist_ok=True);dest=root/job['key']
    model=dict(job=job,domain=domain,etas=list(etas),sources=sources(),native=identity())
    fingerprint=hashlib.sha256(canonical(model)).hexdigest()
    if (dest/'manifest.json').exists():
        m=verify(dest)
        if m['metadata']['fingerprint']!=fingerprint:raise RuntimeError('stale block cache')
        return dest
    if dest.exists():
        if not resume:raise RuntimeError('incomplete block; explicit resume required')
        index=0
        while (root/f'interrupted-{job["key"]}-{index}').exists():index+=1
        dest.rename(root/f'interrupted-{job["key"]}-{index}')
    dest.mkdir();z=load_fit(str(p),job['fit_sha256']);start=time.perf_counter();cpu=time.process_time();rows=[];statuses=[];errors=[];telemetry=[]
    for i in range(job['start'],job['stop']):
        try:r=path(draw(z,i,domain),etas)
        except (ArithmeticError,ValueError) as exc:
            rows.append(np.full((len(etas),13),np.nan));telemetry.append(np.full((len(etas),9),np.nan));statuses.append(['failed_numeric']*len(etas));errors.append(dict(draw_id=i,error=repr(exc)));continue
        rows.append([[a[k] for k in ['L','U','width','displacement','price','numerical_gap','closed_mass','closed_displacement','free_width','quantile_width_enclosure','free_L','free_U','free_displacement']] for a in r])
        statuses.append([a['status'] for a in r])
        telemetry.append([[a[k] for k in ['evaluations','cache_hits','monotone_prunes','quantile_calls','shape_certificate','active']]+[bool(a['tie']),a['boundary_width_error'],a['mode_width_error']] for a in r])
    np.savez_compressed(dest/'path.npz',values=np.asarray(rows),telemetry=np.asarray(telemetry),telemetry_columns=np.array(['evaluations','cache_hits','monotone_prunes','quantile_calls','shape_certificate','active','tie_unknown','boundary_width_error','mode_width_error']),status=np.asarray(statuses),draw_ids=np.arange(job['start'],job['stop']),chain_ids=np.arange(job['start'],job['stop'])//z['weights'].shape[1],within_chain=np.arange(job['start'],job['stop'])%z['weights'].shape[1],columns=np.array(['L','U','width','displacement','price','numerical_gap','closed_mass','closed_displacement','free_width','quantile_width_enclosure','free_L','free_U','free_displacement']))
    write_json(dest/'errors.json',errors)
    seal(dest,dict(schema='mti-cv1-path-block/2',fingerprint=fingerprint,model=model,rows=len(rows)*len(etas),seconds=time.perf_counter()-start,cpu_seconds=time.process_time()-cpu,peak_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,status='complete_numeric' if all(s=='numerical_gap_met' for ss in statuses for s in ss) else 'unresolved_numeric',scientific_qualification=False))
    verify(dest);return dest


def aggregate(jobs,output,allow_historical=False):
    # Never fits, repairs missing shards, or changes grouping.
    rows=[];missing=[];seen=set()
    for job in sorted(jobs,key=lambda j:j['start']):
        ids=set(range(job['start'],job['stop']))
        if seen&ids:raise RuntimeError('duplicated draw IDs')
        seen|=ids;dest=Path(output)/job['key']
        if not (dest/'manifest.json').exists():missing.append(job['key']);continue
        m=verify(dest)
        if m['metadata']['model']['job']!=job:raise RuntimeError('shard job mismatch')
        if not allow_historical and (m['metadata']['model']['sources']!=sources() or m['metadata']['model']['native']!=identity()):raise RuntimeError('stale code/binary block aggregation')
        rows.append(dest)
    return dict(paths=rows,missing=missing,complete=not missing,draws=len(seen))


def run(jobs,fit_path,domain,output,etas,workers=1,resume=False,execute_requested=False):
    if workers<1:raise ValueError('positive worker count')
    if not execute_requested:return dict(jobs=jobs,workers=workers,execution='dry-run; no fitting or extraction')
    if workers>1:
        p=directory()/'parallel_authorization.json'
        if not p.exists():raise RuntimeError('no facility-approved multicore allocation; serial emulation only')
        auth=json.loads(p.read_text())
        if not auth.get('authorized') or workers>min(4,auth.get('cores',0)) or auth.get('memory_MiB',0)<workers*config()['max_RSS_MiB']:raise RuntimeError('worker count not authorized')
        from concurrent.futures import ProcessPoolExecutor
        import multiprocessing
        args=[(j,fit_path,domain,output,etas,resume) for j in jobs]
        with ProcessPoolExecutor(workers,mp_context=multiprocessing.get_context('spawn')) as pool:list(pool.map(_invoke,args))
    else:
        for j in jobs:execute(j,fit_path,domain,output,etas,resume)
    return aggregate(jobs,output)


def _invoke(args):return execute(*args)
