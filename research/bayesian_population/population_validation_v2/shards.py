"""Immutable exact weighted shards, serial execution and read-only aggregation."""
import hashlib,json,sys
from pathlib import Path
import numpy as np
from .weighted import IntegerSweep
from .resources import ROOT,config
from ..comp_validation.dp_diagnostic import restore
from ..comp_validation.portable import encode
from ..storage import canonical,sha,seal,verify,write_json


def sources():
    root=ROOT/'research/bayesian_population'
    return {str(p.relative_to(root)):sha(p) for p in sorted(root.rglob('*')) if p.is_file() and p.suffix in ('.py','.R','.cpp')}


def schedule(fit,draws,chunk=64):
    if not isinstance(draws,int) or not isinstance(chunk,int) or min(draws,chunk)<1:raise ValueError('positive integer sizes required')
    digest=sha(fit)
    return [dict(start=i,stop=min(draws,i+chunk),fit_sha256=digest,key=f'{digest[:16]}-{i:06}-{min(draws,i+chunk):06}') for i in range(0,draws,chunk)]


def fingerprint(job,etas):
    return dict(schema='mti-v2-weighted/1',job=job,etas=encode(list(etas)),sources=sources(),config_sha256=hashlib.sha256(canonical(config())).hexdigest(),python=sys.version,numpy=np.__version__,backend='exact_integer',compiler='N/A Python arbitrary precision')


def execute(job,fit,root,etas,resume=False,workers=1):
    if workers!=1:raise RuntimeError('no actual multi-process allocation; serial only')
    if sha(fit)!=job['fit_sha256']:raise RuntimeError('stale fit hash')
    root=Path(root);root.mkdir(parents=True,exist_ok=True);dest=root/job['key'];model=fingerprint(job,etas)
    if (dest/'manifest.json').exists():
        m=verify(dest)
        if m['metadata']['model']!=model:raise RuntimeError('stale source/config/schema/dependency shard')
        return dest
    if dest.exists():
        if not resume:raise RuntimeError('incomplete shard; explicit resume required')
        index=0
        while (root/f'interrupted-{job["key"]}-{index}').exists():index+=1
        dest.rename(root/f'interrupted-{job["key"]}-{index}')
    dest.mkdir();bank=dict(np.load(fit));count=len(bank['offsets'])-1
    if not 0<=job['start']<job['stop']<=count:raise ValueError('draw range outside bank')
    rows=[]
    for j in range(job['start'],job['stop']):
        try:
            d=restore(bank,j);r=IntegerSweep(d).path(etas);rows.append(dict(draw_id=j,status='complete_finite_law',path=encode(r)))
        except (ValueError,ArithmeticError) as e:rows.append(dict(draw_id=j,status='failed_numeric',error=repr(e)))
    write_json(dest/'rows.json',rows);seal(dest,dict(model=model,draws=len(rows),all_numeric=all(r['status']=='complete_finite_law' for r in rows),posterior_qualified=False));verify(dest);return dest


def aggregate(jobs,root,etas):
    ids=set();rows=[]
    for job in sorted(jobs,key=lambda j:j['start']):
        d=Path(root)/job['key'];m=verify(d)
        if m['metadata']['model']!=fingerprint(job,etas):raise RuntimeError('stale aggregate source/config')
        r=json.loads((d/'rows.json').read_text());expected=list(range(job['start'],job['stop']))
        if [a['draw_id'] for a in r]!=expected or ids.intersection(expected):raise RuntimeError('wrong/duplicated IDs')
        ids.update(expected);rows.extend(r)
    if ids!=set(range(len(ids))):raise RuntimeError('missing draw range')
    return rows
