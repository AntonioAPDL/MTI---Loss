"""Common-bank engineering measurements; no scientific scoring."""
import json,time
import numpy as np
from .resources import directory,config,inputs
from .runner import banks,draw,ids
from .native import build,path as native_path
from .optimized import CachedSolver
from ..functional import path as oldpath
from ..storage import write_json


def compare():
    build();out=directory()/'compare';out.mkdir();c=config();rows=[];failures=[]
    for law,n,domain,z,fit_hash in banks():
        for i in ids(z):
            d=draw(z,i,domain);outputs={};timing={}
            for backend,call in [('reference',lambda:oldpath([d],c['etas'],.9)),('cached_python',lambda:CachedSolver(d).path(c['etas'])),('native',lambda:native_path(d,c['etas']))]:
                start=time.perf_counter();cpu=time.process_time()
                try:
                    result=call();outputs[backend]=result
                    write_json(out/f'{law}-{n}-{i}-{backend}.json',result)
                    errors=[abs(a['width']-b['width'])/d.sigma for a,b in zip(outputs['reference'],result)]
                    bounds=[(a['numerical_gap']+b['numerical_gap'])/d.sigma+1e-9 for a,b in zip(outputs['reference'],result)]
                    passed=all(e<=b for e,b in zip(errors,bounds))
                    if not passed:failures.append(dict(law=law,n=n,draw_id=i,backend=backend,error=max(errors)))
                    rec=dict(law=law,n=n,draw_id=i,backend=backend,fit_sha256=fit_hash,wall_seconds=time.perf_counter()-start,cpu_seconds=time.process_time()-cpu,
                             scaled_width_error=max(errors),agreement_passed=passed,unresolved=sum(r['status']=='unresolved_global_gap' for r in result),
                             shape=result[0].get('shape_certificate',result[0].get('shape','not inspected')),
                             evaluations=result[-1].get('evaluations'),cache_hits=result[-1].get('cache_hits'),monotone_prunes=result[-1].get('monotone_prunes'))
                except Exception as exc:
                    rec=dict(law=law,n=n,draw_id=i,backend=backend,status='failure',error=repr(exc),wall_seconds=time.perf_counter()-start,cpu_seconds=time.process_time()-cpu)
                    failures.append(rec)
                rows.append(rec);print(rec,flush=True)
        write_json(out/f'{law}-{n}-progress.json',rows)
    write_json(out/'results.json',rows);write_json(out/'failures.json',failures)


def fullpaths(label="fullpaths"):
    from .blocks import schedule,run as run_blocks,aggregate
    from ..native import workdir
    from .proofs import assess_targets as assess
    from ..storage import verify,sha
    c=config();out=directory()/label;out.mkdir();rows=[]
    comparison=json.loads((directory()/'compare/results.json').read_text())
    parity=json.loads((directory()/('final-parity-v2/results.json' if label.endswith('v2') else 'final-parity/results.json')).read_text())
    if not all(r['passed'] and r['unresolved']==0 for r in parity):raise RuntimeError('final-backend parity gate unresolved')
    if any(not r.get('agreement_passed',False) or r.get('unresolved',1)>0 for r in comparison):
        raise RuntimeError('matched numerical comparison not passed; no full expansion')
    for law,n,domain,z,fit_hash in banks():
        fit_path=inputs()/f'engineering-benchmark-v3/{law}-{n}/parameters.npz'
        qualified=law=='normal' and n==500 # verified archived state + terminal cohort only
        numerics_only=True
        stages=[64,256]+([4000] if n==500 else [])
        dest=out/f'{law}-{n}';started=time.perf_counter();cpu=time.process_time()
        for count in stages:
            jobs=schedule(f'{law}-{n}',fit_hash,count,64)
            planned=run_blocks(jobs,fit_path,domain,dest,c['etas'],execute_requested=True)
            manifests=[verify(p) for p in planned['paths']]
            elapsed=time.perf_counter()-started;used=time.process_time()-cpu
            errors=sum(m['metadata']['status']!='complete_numeric' for m in manifests)
            record=dict(law=law,n=n,draws=count,finite_rows=count*12,unconstrained_solves=count,wall_seconds=elapsed,cpu_seconds=used,unresolved_blocks=errors,
                        qualified_state_only=qualified,numerical_only=numerics_only,scientific_result=False)
            print(record,flush=True);write_json(out/f'{law}-{n}-{count}.json',record);rows.append(record)
            if errors:break
            if count==256 and elapsed/count*4000>1300:
                write_json(out/f'{law}-{n}-resource-stop.json',dict(projected_seconds=elapsed/count*4000,reason='1800s invocation limit'))
                break
        if stages[-1]==4000 and (dest/schedule(f'{law}-{n}',fit_hash,4000,64)[-1]['key']/'manifest.json').exists():
            jobs=schedule(f'{law}-{n}',fit_hash,4000,64);a=aggregate(jobs,dest)
            arrays=np.concatenate([np.load(p/'path.npz')['values'] for p in a['paths']]);statuses=np.concatenate([np.load(p/'path.npz')['status'] for p in a['paths']])
            # Preserve chain/time and all eta targets, not only one timing draw.
            np.savez_compressed(out/f'{law}-{n}-all-targets.npz',values=arrays,status=statuses,etas=np.array(c['etas']))
            names=[];values=[]
            trace=z['trace'][...,:3].reshape(4000,3)
            values.append(trace);names+=['mu','sigma','CDF_data_median']
            for index,eta in enumerate(c['etas']):
                values.append(arrays[:,index,:5]);names += [f'{name}_eta{eta}' for name in ['L','U','W','delta','Price']]
            vals=np.concatenate(values,axis=1).reshape(4,1000,-1)
            if np.isfinite(vals).all():
                gate=assess(vals,names,out/f'{law}-{n}-diagnostics',includes_functionals=True)
                gate.update(state_prequalified=qualified,terminal_max=float(z['weights'][...,-1].max()),numerical_only=numerics_only)
                write_json(out/f'{law}-{n}-target-quality.json',gate)
    write_json(out/'results.json',rows)


def final_parity(label="final-parity"):
    build();out=directory()/label;out.mkdir();c=config();rows=[]
    for law,n,domain,z,digest in banks():
        bank_ids=ids(z)
        for j,i in enumerate(bank_ids):
            d=draw(z,i,domain);reference=json.loads((directory()/f'compare/{law}-{n}-{i}-reference.json').read_text())
            start=time.perf_counter();cpu=time.process_time();r=native_path(d,c['etas'])
            error=max(abs(a['width']-b['width'])/d.sigma for a,b in zip(reference,r))
            passed=all(abs(a['width']-b['width'])<=a['numerical_gap']+b['numerical_gap']+1e-9*d.sigma for a,b in zip(reference,r))
            tight=None
            if j in [0,len(bank_ids)-1]:
                fine=native_path(d,c['etas'],relative_gap=1e-8)
                tight=max(abs(a['width']-b['width'])/d.sigma for a,b in zip(r,fine))
                passed=passed and all(abs(a['width']-b['width'])<=a['numerical_gap']+b['numerical_gap']+1e-9*d.sigma for a,b in zip(r,fine))
            rows.append(dict(law=law,n=n,id=i,passed=passed,max_scaled_width_error=error,tightening_max_scaled=tight,wall_seconds=time.perf_counter()-start,cpu_seconds=time.process_time()-cpu,
                             endpoint_max_scaled=max(max(abs(a['L']-b['L']),abs(a['U']-b['U'])) for a,b in zip(reference,r))/d.sigma,
                             unresolved=sum(a['status']!='numerical_gap_met' for a in r)))
        print(dict(law=law,n=n,draws=len(bank_ids),passed=all(r['passed'] for r in rows)),flush=True)
    write_json(out/'results.json',rows)
    if not all(r['passed'] and r['unresolved']==0 for r in rows):raise RuntimeError('final native equivalence unresolved')
