"""Small n500 BB/DP extraction cost only, no truth or method scoring."""
import time
import numpy as np
from .resources import directory,config
from .runner import banks
from .weighted import ExactSweep
from ..engines import bb,direct_dp,generator
from ..inference import save_fit
from ..storage import write_json


def run(label="weighted-cost"):
    out=directory()/label;out.mkdir();rows=[];c=config()
    for law,n,domain,z,digest in banks():
        if n!=500:continue
        for model in ['BB','DP']:
            seed=int(generator(c['engineering_seed'],6,3,int(law=='heavy'),int(model=='DP')).bit_generator.random_raw());start=time.perf_counter();cpu=time.process_time()
            ds=bb(z['data'],64,seed) if model=='BB' else direct_dp(z['data'],64,seed,domain=domain)
            fit_cpu=time.process_time()-cpu;fit_wall=time.perf_counter()-start;dest=out/f'{law}-{model}';save_fit({'draws':ds},dest)
            start=time.perf_counter();cpu=time.process_time();paths=[ExactSweep(d,.9).path(c['etas']+[float('inf')]) for d in ds]
            rec=dict(law=law,n=n,model=model,seed=seed,draws=64,solves=832,fit_cpu=fit_cpu,fit_wall=fit_wall,extraction_cpu=time.process_time()-cpu,extraction_wall=time.perf_counter()-start,source_fit_sha256=digest,qualified=False,scope='numerical cost subset; n500 sample fixed, projected bank costs are not measured full runs')
            write_json(dest/'paths.json',[[{**r,'eta':'infinity' if np.isinf(r['eta']) else r['eta']} for r in rr] for rr in paths]);rows.append(rec);print(rec,flush=True)
    write_json(out/'results.json',rows)
