"""Bounded engineering timing, not the 32-per-cell development panel."""
from pathlib import Path
import json, time, resource
from .native import workdir
from .engines import dpm, Prior, generator,configured_prior
from .functional import optimum
from .diagnostics import assess
from .populations import generate
import numpy as np


def run(config,label='engineering-benchmark-v3'):
    root=workdir()/label;root.mkdir(parents=True,exist_ok=True)
    rows=[]
    for law,domain in [('normal','real'),('heavy','positive')]:
        for n in [100,500]:
            x,_=generate(law,n,0,config['seeds']['engineering'],phase=0)
            seed=int(generator(config['seeds']['engineering'],n,int(domain=='positive'),23).bit_generator.random_raw())
            start=time.perf_counter();cpu=time.process_time()
            fit=dpm(x,seed=seed,domain=domain,prior=configured_prior(config,domain),
                    **{k:config['mcmc'][k] for k in ['warmup','chains','K']},draws=config['mcmc']['retained'])
            fit_seconds=time.perf_counter()-start;cpu_seconds=time.process_time()-cpu
            dest=root/f'{law}-{n}';dest.mkdir(exist_ok=True)
            np.savez_compressed(dest/'parameters.npz',data=x,weights=fit['weights'],location=fit['location'],variance=fit['variance'],trace=fit['trace'])
            gate=assess(fit['trace'][...,:3],['mu','sigma','cdf_data_median'],dest)
            timings=[];results=[]
            # A timing subset is not substituted for the required posterior
            # functional sample or an Rhat/ESS check of W/price.
            indices=np.linspace(0,len(fit['draws'])-1,8,dtype=int)
            for i in indices:
                for eta in [.1,np.inf]:
                    start=time.perf_counter();s=optimum(fit['draws'][i],eta=eta,**config['solver'])
                    timings.append(time.perf_counter()-start)
                    results.append({k:s[k] for k in ['width','numerical_gap','evaluations','status']})
            row=dict(law=law,n=n,fit_seconds=fit_seconds,fit_cpu_seconds=cpu_seconds,
                     solver_seconds_p50=float(np.median(timings)),solver_seconds_p90=float(np.quantile(timings,.9)),
                     solver_calls=len(timings),full_prior_draws=len(fit['draws']),
                     estimated_full_path_seconds=fit_seconds+len(fit['draws'])*(len(config['etas'])+1)*float(np.quantile(timings,.9)),
                     peak_process_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                     parameter_bytes=(dest/'parameters.npz').stat().st_size,
                     parameter_sha256=fit['metadata']['parameter_sha256'],
                     state_diagnostic_passed=gate['passed'],functional_diagnostic_passed=False,
                     solver_results=results,diagnostics=gate)
            rows.append(row);(root/'benchmark.json').write_text(json.dumps(rows,indent=2)+'\n')
            print(json.dumps({k:v for k,v in row.items() if k not in ['solver_results','diagnostics']}),flush=True)
    return rows
