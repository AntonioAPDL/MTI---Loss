"""Prespecified fixed-fixture sensitivity; no prior selection or study scoring."""
import json,time
from pathlib import Path
import numpy as np
from .resources import config,directory
from .runner import banks,draw
from .native import build,path
from ..engines import generator,dpm,configured_prior
from ..diagnostics import assess
from ..decisions import joint_probability
from ..inference import save_fit
from ..storage import write_json


def run():
    build();c=config();old=json.loads((Path(__file__).resolve().parents[1]/'config.json').read_text());out=directory()/'sensitivity';out.mkdir();rows=[]
    for law,n,domain,z,digest in banks():
        if n!=500:continue
        variants=['stronger'] if domain=='real' else ['stronger','weaker']
        for variant in variants:
            seed=int(generator(c['engineering_seed'],73,int(domain=='positive'),int(variant=='weaker')).bit_generator.random_raw())
            start=time.perf_counter();cpu=time.process_time();dest=out/f'{law}-{variant}';dest.mkdir()
            fit=dpm(z['data'],draws=1000,warmup=1000,chains=4,K=20,seed=seed,domain=domain,prior=configured_prior(old,domain,variant),diagnostic_state=True)
            save_fit(fit,dest);np.savez_compressed(dest/'extra-state.npz',values=fit['sampler_states'],allocation_counts=fit['allocation_counts'])
            state=assess(np.concatenate([fit['trace'][...,:3],fit['sampler_states']],axis=2),['mu','sigma','CDF_data_median','global_location','occupied','empty_raw_second_share','occupied_max_variance','empty_weight'],dest/'diagnostics')
            ids=[ch*1000+int(i) for ch in range(4) for i in np.linspace(0,999,16)]
            r=[path(fit['draws'][i],c['etas']) for i in ids]
            np.savez_compressed(dest/'timing-paths.npz',values=np.array([[[a[k] for k in ['L','U','width','price','displacement']] for a in rr] for rr in r]),ids=np.array(ids))
            q=joint_probability(fit['draws'],np.array([[float(z['data'].min()),float(z['data'].max())]]),chains=4)
            rec=dict(law=law,n=n,variant=variant,seed=seed,state=state,terminal_max=float(fit['weights'][...,-1].max()),target_draws=64,
               width_median_subset=float(np.median([rr[4]['width'] for rr in r])),price_median_subset=float(np.median([rr[4]['price'] for rr in r])),
               Range_q=float(q['joint_lower'][0]),Range_q_MCSE=float(q['mcse'][0]),mu_mean=float(fit['trace'][...,0].mean()),sigma_mean=float(fit['trace'][...,1].mean()),
               seconds=time.perf_counter()-start,cpu_seconds=time.process_time()-cpu,qualified=False,
               scope='descriptive computational sensitivity on archived sample; no stable posterior contrast asserted')
            write_json(dest/'result.json',rec);rows.append(rec);print({k:v for k,v in rec.items() if k!='state'},flush=True)
    write_json(out/'results.json',rows)
