"""Post-gate diagnosis on fixed saved populations; no new MCMC or gate changes."""
import json,resource,time
import numpy as np
from .worker import OUT,load_chain,fixture,prior,unpack
from .unit_diagnostics import latest
from .controller import charge
from ..comp_validation.native import path
from ..storage import write_json


def run():
    start=time.process_time();rows=[];resource.setrlimit(resource.RLIMIT_CPU,(300,301))
    for group,state in sorted(latest('qualification').items()):
        j=state['job']
        if not state['passed'] or j['sampler']!='collapsed':continue
        x,domain,_=fixture(j['fixture']);sd=float(np.std(x,ddof=1));z,identity,meta=load_chain(j['chain_keys'][0],j['draws'])
        for draw in [0,j['draws']//2]:
            d=unpack(z,draw,domain,prior(j['prior'],domain),meta[draw]['population']);values=[]
            for tolerance in [1e-6,1e-8,1e-10]:
                try:r=path(d,[.1],relative_gap=tolerance)[0];values.append(dict(tolerance=tolerance,**{k:r[k] for k in ['L','U','width','price','status','numerical_gap','price_error_bound']}))
                except (ArithmeticError,ValueError) as exc:values.append(dict(tolerance=tolerance,error=repr(exc)))
            successful=[r for r in values if 'error' not in r]
            if len(successful)>1:
                ref=successful[-1]
                for r in successful:
                    for k in ['L','U','width','price']:r[k+'_scaled_difference_from_tightest']=abs(r[k]-ref[k])/sd
            rows.append(dict(group=group,draw=draw,sample_SD=sd,results=values))
    rec=dict(scope='post-gate explanation on fixed saved draws; no threshold change, reranking, posterior qualification or new scientific observation',rows=rows,CPU_seconds=time.process_time()-start)
    write_json(OUT/'fixed-population-numerical-audit.json',rec);charge(dict(key='fixed-population-numerical-audit',exit_code=0,CPU_seconds=rec['CPU_seconds']+1));print(json.dumps(rec,indent=2))


if __name__=='__main__':run()
