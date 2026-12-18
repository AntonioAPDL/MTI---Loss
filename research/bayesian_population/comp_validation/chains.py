"""Deterministic independent chain jobs; actual multicore needs allocation."""
import hashlib,json
import numpy as np
from .resources import directory,config
from ..engines import dpm


def _chain(args):
    data,kwargs,chain=args
    return dpm(data,chains=1,chain_offset=chain,**kwargs)


def fit_chains(data,*,chains=4,workers=1,**kwargs):
    if not isinstance(chains,int) or chains<1 or not isinstance(workers,int) or workers<1:raise ValueError('positive counts required')
    if 'chain_offset' in kwargs:raise ValueError('chain IDs are assigned by the job plan')
    tasks=[(np.asarray(data,float).copy(),kwargs,j) for j in range(chains)]
    if workers>1:
        p=directory()/'parallel_authorization.json'
        if not p.exists():raise RuntimeError('facility-approved cores and memory required')
        auth=json.loads(p.read_text())
        if not auth.get('authorized') or workers>min(4,auth.get('cores',0)) or auth.get('memory_MiB',0)<workers*config()['max_RSS_MiB']:raise RuntimeError('allocation insufficient')
        from concurrent.futures import ProcessPoolExecutor
        import multiprocessing
        with ProcessPoolExecutor(workers,mp_context=multiprocessing.get_context('spawn')) as pool:parts=list(pool.map(_chain,tasks))
    else:parts=[_chain(task) for task in tasks]
    out={k:np.concatenate([p[k] for p in parts],axis=0) for k in ['weights','location','variance','trace']}
    for key in ['sampler_states','allocation_counts']:
        out[key]=None if parts[0][key] is None else np.concatenate([p[key] for p in parts])
    out['draws']=[d for p in parts for d in p['draws']]
    out['metadata']=dict(parts[0]['metadata'],chains=chains,chain_offset=0,parallel_workers=workers,
        parameter_sha256=hashlib.sha256(out['weights'].tobytes()+out['location'].tobytes()+out['variance'].tobytes()).hexdigest(),diagnostics_status='not checked')
    return out
