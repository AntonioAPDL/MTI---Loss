"""Resumable development shards and strictly gated prospective confirmation."""
from pathlib import Path
import hashlib,json,time,traceback,resource
from dataclasses import asdict
import numpy as np
from .native import workdir
from .storage import write_json,seal,verify,sha,source_hashes,canonical,require_confirmation_lock
from .inference import fit_population,functional_prediction,save_fit,operational_prediction
from .engines import generator


def schedule(config,phase='development',target='functional'):
    from .populations import FUNCTIONAL,OPERATIONAL
    if phase=='development':
        laws=FUNCTIONAL if target=='functional' else OPERATIONAL
        sizes=config['development']['sample_sizes'] if target=='functional' else [500]
        R=config['development']['functional_per_cell' if target=='functional' else 'operational_per_law']
    else:
        require_confirmation_lock(workdir(),config)
        tier=config['confirmation']['tier']
        if tier not in ('full','reduced'):raise RuntimeError('confirmation resource tier not locked')
        laws=FUNCTIONAL if target=='functional' else OPERATIONAL;sizes=[500]
        R=config['confirmation'][f'{target}_R_{tier}']
    return [dict(phase=phase,target=target,law=law,n=n,index=j,model=model)
            for law in laws for n in sizes for j in range(R) for model in ('BB','DP','DPM')]


def key(job):
    return '{phase}-{target}-{law}-{n}-{index:05}-{model}'.format(**job)


def fit_only(job,config):
    from .populations import generate,FUNCTIONAL,OPERATIONAL
    gate_path=workdir()/'engineering_gate.json'
    if not gate_path.exists() or not json.loads(gate_path.read_text()).get('passed'):
        raise RuntimeError('engineering gate unresolved; no study samples may be generated')
    if job['phase']!='development':require_confirmation_lock(workdir(),config)
    dest=workdir()/'predictions'/key(job)
    hashes=source_hashes();config_digest=hashlib.sha256(canonical(config)).hexdigest()
    if (dest/'manifest.json').exists():
        m=verify(dest)
        if m['metadata']['source_hashes']!=hashes or m['metadata']['config_sha256']!=config_digest:
            raise RuntimeError('stale prediction cache; retain old shard and use a versioned run directory')
        return dest
    if dest.exists():raise RuntimeError('partial shard requires explicit reconciliation; will not overwrite')
    dest.mkdir(parents=True)
    phase=1 if job['phase']=='development' else 2
    entropy=config['seeds']['development' if phase==1 else 'confirmation_'+job['target']]
    x,truth=generate(job['law'],job['n'],job['index'],entropy,phase)
    domain=config['support'][job['law']] if job['target']=='functional' else 'positive'
    model_id={'BB':1,'DP':2,'DPM':3}[job['model']]
    law_id=(FUNCTIONAL+OPERATIONAL).index(job['law'])
    seed=int(generator(entropy,phase,law_id,job['n'],job['index'],model_id,20).bit_generator.random_raw())
    np.save(dest/'data.npy',x,allow_pickle=False)
    write_json(dest/'input.json',{'support':domain,'seed':seed,'data_sha256':sha(dest/'data.npy')})
    # The truth file is recorded separately, never an argument to fit_population.
    write_json(dest/'truth.json',truth)
    started=time.perf_counter()
    try:
        if job['target']=='operational':
            prediction=operational_prediction(x,domain,config,seed,job['model'],dest)
            if job['model']=='BB':
                from .legacy_adapter import frozen_prediction
                frozen_prediction(x,seed,dest/'frozen-benchmarks',operational=True)
        else:
            from copy import deepcopy
            controls=deepcopy(config);attempts=[]
            while True:
                fit=fit_population(x,domain,controls,seed,job['model'])
                attempt=dest/f'retained-{controls["mcmc"]["retained"]}'
                save_fit(fit,attempt)
                prediction=functional_prediction(fit,controls,attempt/'diagnostics')
                attempts.append(dict(retained=controls['mcmc']['retained'],quality=prediction['quality']))
                if (job['model']!='DPM' or prediction['quality']['passed']
                        or not prediction['quality']['numerical_passed']
                        or not prediction['quality'].get('terminal_mass_passed',True)
                        or controls['mcmc']['retained']>=config['mcmc']['maximum_retained']):break
                controls['mcmc']['retained']*=config['mcmc']['extension_multiplier']
            rows=prediction.pop('rows')
            numeric_columns=['eta','L','U','width','price','raw_price','price_error_bound','numerical_gap','free_width']
            np.savez_compressed(dest/'path.npz',values=np.array([[r[k] for k in numeric_columns] for r in rows]),
                                 columns=np.array(numeric_columns),status=np.array([r['status'] for r in rows]))
            prediction['metadata']=fit['metadata'];prediction['chain_attempts']=attempts
        write_json(dest/'prediction.json',prediction)
        status='complete' if prediction['quality']['passed'] else 'unresolved_diagnostics'
    except Exception as exc:
        status='failure'
        write_json(dest/'failure.json',dict(error=repr(exc),traceback=traceback.format_exc()))
    info=dict(schema='mti-bp-prediction/1',job=job,source_hashes=hashes,config_sha256=config_digest,
              status=status,seconds=time.perf_counter()-started,
              peak_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    seal(dest,info)
    return dest


def score_only(directory,config):
    from .populations import oracle,truth
    d=Path(directory);manifest=verify(d);job=manifest['metadata']['job']
    if (manifest['metadata']['source_hashes']!=source_hashes() or
            manifest['metadata']['config_sha256']!=hashlib.sha256(canonical(config)).hexdigest()):
        raise RuntimeError('stale source/config scoring request; retain original shard')
    if job['phase']!='development':require_confirmation_lock(workdir(),config)
    if (manifest['metadata']['status']=='failure' or
            (manifest['metadata']['status']!='complete' and job['target']=='functional')):
        return {'key':key(job),'available':False,'status':manifest['metadata']['status'],'rows':[]}
    pred=json.loads((d/'prediction.json').read_text());meta=json.loads((d/'truth.json').read_text())
    rows=[];unit=meta['multiplier']
    if job['target']=='operational':
        actions=[[job['model']+'-common',*pred['action']['interval'],1.]] if pred['action']['interval'] is not None else []
        if job['model']=='BB':
            actions+= [r[:4] for r in json.loads((d/'frozen-benchmarks/legacy-actions.json').read_text())]
        scored=[]
        for method,L,U,weight in actions:
            p,m,mu,sd=truth(job['law'],np.array([L,U])/unit)
            mass=float(np.diff(p)[0]);disp=float(np.diff(m)[0]/mass-mu) if mass>0 else None
            content=mass>=config['content'];mean=disp is not None and abs(disp)<=config['eta']*sd
            scored.append(dict(method=method,L=L,U=U,weight=weight,width=(U-L)/unit/sd,
                   content=int(content),mean=int(mean),joint=int(content and mean),mass=mass,displacement=disp))
        return dict(key=key(job),available=bool(actions),status='scored',job=job,actions=scored,
                    prediction_manifest_sha256=sha(d/'manifest.json'))
    for summary in pred['summaries']:
        eta=summary['eta'];target=oracle(job['law'],eta);free=oracle(job['law'],np.inf)
        targets=[target['L'],target['U'],target['W'],target['W']-free['W']]
        for i,name in enumerate(['L','U','W','Price']):
            if target['tie'] and name in ('L','U'):
                rows.append(dict(eta=eta,target=name,status='nonunique endpoint; not scored'))
                continue
            lo,med,hi=[summary[q][i]/unit for q in ['lower','median','upper']]
            rows.append(dict(eta=eta,target=name,status='scored',coverage=int(lo<=targets[i]<=hi),
                  error=(med-targets[i])/target['sd'],absolute_error=abs(med-targets[i])/target['sd'],
                  length=(hi-lo)/target['sd'],oracle=targets[i],median=med))
    return dict(key=key(job),available=True,status='scored',job=job,
                prediction_manifest_sha256=sha(d/'manifest.json'),rows=rows)


def aggregate(config,phase='development',target='functional'):
    plan=schedule(config,phase,target);rows=[];missing=[];keys=set()
    for job in plan:
        k=key(job)
        if k in keys:raise RuntimeError('duplicate schedule key')
        keys.add(k);d=workdir()/'predictions'/k
        if not (d/'manifest.json').exists():missing.append(k);continue
        rows.append(score_only(d,config))
    result=dict(expected=len(plan),recorded=len(rows),missing=missing,
                unresolved=sum(not r['available'] for r in rows),rows=rows,complete=not missing)
    return result


def lock(config):
    # This is deliberately fail-closed until the complete prescribed panel and
    # all independent numerical/diagnostic gates are evidenced.
    gate=json.loads((workdir()/'engineering_gate.json').read_text())
    if not gate.get('passed'):raise RuntimeError('engineering gate unresolved')
    panels=[aggregate(config,target=target) for target in ['functional','operational']]
    if any(not d['complete'] or d['unresolved'] for d in panels):
        raise RuntimeError('complete trustworthy development panel required before lock')
    if config['confirmation']['tier'] not in ('full','reduced'):
        raise RuntimeError('approved resource tier not selected')
    resource_record=json.loads((workdir()/'resource_authorization.json').read_text())
    if not resource_record.get('authorized'):raise RuntimeError('resource authorization missing')
    value=dict(engineering_passed=True,development_complete=True,resource_authorized=True,
               source_hashes=source_hashes(),config_sha256=hashlib.sha256(canonical(config)).hexdigest(),
               seeds=config['seeds'],engineering_gate_sha256=sha(workdir()/'engineering_gate.json'))
    write_json(workdir()/'confirmation.lock.json',value)
    return value
