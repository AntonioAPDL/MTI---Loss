"""State-first repeats and archived tail diagnosis; no scientific comparison."""
import json,time
import numpy as np
from .resources import directory,config
from .runner import banks,draw
from ..native import workdir
from ..engines import dpm,configured_prior,generator
from ..diagnostics import assess
from ..priors import predictive_moment
from ..storage import write_json,sha


def targets(z,domain,output,full=True):
    C,B,K=z['weights'].shape;values=[]
    for i in range(C*B):
        d=draw(z,i,domain);q=d.quantile(np.array([.99,.999]));t=10.
        mass=float(d.survival(t));tail=float(d.mu-d.partial_moment(t,1))
        weights=z['weights'].reshape(-1,K)[i];loc=z['location'].reshape(-1,K)[i];v=z['variance'].reshape(-1,K)[i]
        # Kernel-count summaries are descriptive, not allocation occupancy.
        values.append([d.mu,d.sigma,float(d.cdf(1 if domain=='positive' else 0)),q[0],q[1],mass,tail,
                       1/np.sum(weights*weights),np.max(v),np.sum(weights*v),weights[-1]])
    a=np.asarray(values).reshape(C,B,-1)
    names=['mu','sigma','CDF_anchor','Q99','Q999','tail_mass_10','tail_first_10','effective_components','max_variance','weighted_variance','terminal_weight']
    np.savez_compressed(output/'targets.npz',values=a,names=np.array(names))
    gate=assess(a,names,output/'diagnostics',includes_functionals=False)
    return gate,a,names


def run():
    c=config();old=json.loads((__import__('pathlib').Path(__file__).resolve().parents[1]/'config.json').read_text());out=directory()/'posterior';out.mkdir();rows=[]
    for law,n,domain,z,digest in banks():
        dest=out/f'archived-{law}-{n}';dest.mkdir();start=time.perf_counter();gate,a,names=targets(z,domain,dest)
        rows.append(dict(id=dest.name,fit_sha256=digest,law=law,n=n,K=20,state_and_tail_gate=gate,
                         terminal_max=float(z['weights'][...,-1].max()),seconds=time.perf_counter()-start,
                         chain_means=a.mean(axis=1).tolist(),target_names=names,qualified=False))
        for K in [20,40]:
            seed=int(generator(c['engineering_seed'],7,0 if law=='normal' else 1,n,K,0).bit_generator.random_raw())
            dest=out/f'repeat-{law}-{n}-K{K}';dest.mkdir();start=time.perf_counter();cpu=time.process_time()
            fit=dpm(z['data'],draws=1000,warmup=1000,chains=4,K=K,seed=seed,domain=domain,prior=configured_prior(old,domain),diagnostic_state=True)
            np.savez_compressed(dest/'parameters.npz',data=z['data'],weights=fit['weights'],location=fit['location'],variance=fit['variance'],trace=fit['trace'],sampler_states=fit['sampler_states'],allocation_counts=fit['allocation_counts'])
            gate=assess(np.concatenate([fit['trace'][...,:3],fit['sampler_states']],axis=2),['mu','sigma','CDF_data_median','global_location','occupied_components','empty_raw_second_share','occupied_max_variance','empty_weight'],dest/'state')
            terminal=float(fit['weights'][...,-1].max());qualified=gate['passed'] and terminal<=.001
            rows.append(dict(id=dest.name,law=law,n=n,K=K,seed=seed,state_gate=gate,terminal_max=terminal,terminal_passed=terminal<=.001,
                             qualified_state_only=qualified,full_target_qualified=False,seconds=time.perf_counter()-start,cpu_seconds=time.process_time()-cpu,
                             fit_sha256=sha(dest/'parameters.npz')))
            # State failure blocks costly full functionals. A preserved numeric
            # target diagnostic uses a separately qualified archived cohort.
            print({k:v for k,v in rows[-1].items() if k!='state_gate'},flush=True)
            write_json(out/f'{dest.name}-result.json',rows[-1])
    write_json(out/'results.json',rows)
