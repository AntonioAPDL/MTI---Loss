"""Data-only operational predictor. No generating law, truth or hidden units."""
import hashlib,json,time
from pathlib import Path
import numpy as np
from .dp import sample
from .resources import config
from .shards import sources
from ..decisions import common_decision
from ..inference import save_fit
from ..storage import canonical,write_json,seal,verify
from ..comp_validation.portable import encode


def predict(data,domain,search_seed,check_seed,destination,variant='primary',resume=False):
    x=np.asarray(data,float);dest=Path(destination);c=config()
    if len(x)!=500 or search_seed==check_seed:raise ValueError('n500 independent banks required')
    identity=dict(schema='mti-v2-closed-prediction/1',data_sha256=hashlib.sha256(x.tobytes()).hexdigest(),domain=domain,search_seed=int(search_seed),check_seed=int(check_seed),variant=variant,sources=sources(),config_sha256=hashlib.sha256(canonical(c)).hexdigest(),policy='unchanged common .99/.997 iid768 independent check, Range backup',coupling='BB/DP use same observed-W coordinates; banks independent')
    if (dest/'manifest.json').exists():
        m=verify(dest)
        if m['metadata']['identity']!=identity:raise RuntimeError('stale prediction; no silent reuse')
        return json.loads((dest/'prediction.json').read_text())
    if dest.exists():
        if not resume:raise RuntimeError('incomplete prediction; explicit resume required')
        k=0
        while dest.with_name(dest.name+f'-interrupted-{k}').exists():k+=1
        dest.rename(dest.with_name(dest.name+f'-interrupted-{k}'))
    dest.mkdir(parents=True);np.save(dest/'data.npy',x,allow_pickle=False);rows=[]
    for model in ['BB','DP']:
        start=time.perf_counter();cpu=time.process_time();out=dest/model;out.mkdir()
        try:
            a=sample(x,768,int(search_seed),domain,variant,model=model);b=sample(x,768,int(check_seed),domain,variant,model=model)
            save_fit({'draws':a},out/'search');save_fit({'draws':b},out/'check')
            d=common_decision(x,a,b);write_json(out/'decision.json',encode(d));row=dict(model=model,variant=variant,available=True,interval=d['interval'],posterior_approved=d['posterior_approved'],fallback=d['fallback'],status=d['status'],attempts=d['attempts'],backup_q_lower=d['backup_q_lower'],backup_q_upper=d['backup_q_upper'],draws_search=768,draws_check=768,search_truncation_union_risk=sum(v.metadata.get('moment_risk',0) for v in a),check_truncation_union_risk=sum(v.metadata.get('moment_risk',0) for v in b))
        except (ArithmeticError,ValueError) as e:row=dict(model=model,variant=variant,available=False,status='failed_fit_or_check',error=repr(e))
        row.update(CPU_seconds=time.process_time()-cpu,wall_seconds=time.perf_counter()-start);rows.append(row)
    result=dict(identity=identity,models=rows);write_json(dest/'prediction.json',encode(result));seal(dest,dict(identity=identity,predictions_sealed_before_score=True));verify(dest);return result
