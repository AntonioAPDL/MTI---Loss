"""One prespecified invariant location-block alternative, never the default."""
import json,time
from pathlib import Path
import numpy as np
from .resources import config,directory
from .runner import banks
from .native import build,path
from ..engines import dpm,configured_prior,generator
from ..diagnostics import assess
from ..decisions import joint_probability
from ..storage import write_json,sha


def run():
    build();c=config();old=json.loads((Path(__file__).resolve().parents[1]/'config.json').read_text());out=directory()/'collapsed';out.mkdir();rows=[]
    for law,n,domain,z,digest in banks():
        for K in [20,40]:
            seed=int(generator(c['engineering_seed'],74,int(domain=='positive'),n,K).bit_generator.random_raw())
            dest=out/f'{law}-{n}-K{K}';dest.mkdir();start=time.perf_counter();cpu=time.process_time()
            fit=dpm(z['data'],draws=1000,warmup=1000,chains=4,K=K,seed=seed,domain=domain,prior=configured_prior(old,domain),diagnostic_state=True,global_update='collapsed')
            fit_cpu=time.process_time()-cpu;fit_wall=time.perf_counter()-start
            np.savez_compressed(dest/'parameters.npz',data=z['data'],weights=fit['weights'],location=fit['location'],variance=fit['variance'],trace=fit['trace'],sampler_states=fit['sampler_states'],allocation_counts=fit['allocation_counts'])
            values=np.concatenate([fit['trace'][...,:3],fit['sampler_states']],axis=2)
            names=['mu','sigma','CDF_data_median','global_location','occupied_components','empty_raw_second_share','occupied_max_variance','empty_weight']
            state=assess(values,names,dest/'state');terminal=float(fit['weights'][...,-1].max());eligible=bool(state['passed'] and terminal<=.001)
            ids=[ch*1000+int(i) for ch in range(4) for i in np.linspace(0,999,16)]
            subset=[];errors=[]
            for i in ids:
                try:subset.append([[r[k] for k in ['L','U','width','price','displacement']] for r in path(fit['draws'][i],c['etas'])])
                except ArithmeticError as exc:subset.append(np.full((12,5),np.nan));errors.append(dict(draw=i,error=repr(exc)))
            np.savez_compressed(dest/'subset-paths.npz',values=np.array(subset),draw_ids=np.array(ids))
            q=joint_probability(fit['draws'],np.array([[z['data'].min(),z['data'].max()]]),chains=4)
            record=dict(law=law,n=n,K=K,domain=domain,seed=seed,fit_cpu=fit_cpu,fit_wall=fit_wall,state=state,terminal_max=terminal,state_terminal_passed=eligible,
                        subset_draws=64,subset_errors=errors,Range_q=float(q['joint_lower'][0]),Range_q_MCSE=float(q['mcse'][0]),
                        Range_constant_indicator=bool(q['joint_lower'][0] in (0,1)),full_target_passed=False,
                        parameter_sha256=sha(dest/'parameters.npz'),seconds=time.perf_counter()-start,cpu_seconds=time.process_time()-cpu,
                        scope='same finite posterior; alternative transition only; no scientific performance inference')
            write_json(dest/'result.json',record);rows.append(record);print({k:v for k,v in record.items() if k not in ['state','subset_errors']},flush=True)
    write_json(out/'results.json',rows)
