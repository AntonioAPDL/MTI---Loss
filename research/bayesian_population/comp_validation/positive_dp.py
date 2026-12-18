"""Predeclared small positive-domain coupled truncation engineering bank."""
import numpy as np
from ..engines import direct_dp,generator
from ..inference import save_fit
from ..storage import write_json,seal
from .resources import directory,config
from .weighted import ExactSweep


def run():
    c=config();out=directory()/'positive-dp';out.mkdir();x=np.exp(np.linspace(-1,1,21))
    seed=int(generator(c['engineering_seed'],6,2).bit_generator.random_raw())
    a=direct_dp(x,64,seed,domain='positive');b=direct_dp(x,64,seed,domain='positive',absolute_moment_error=1e-10)
    save_fit({'draws':a},out/'coarse');save_fit({'draws':b},out/'fine');np.save(out/'data.npy',x,allow_pickle=False)
    rows=[]
    for j,(aa,bb) in enumerate(zip(a,b)):
        ra=ExactSweep(aa,.9).path(c['etas']+[np.inf]);rb=ExactSweep(bb,.9).path(c['etas']+[np.inf])
        rows.append(dict(draw=j,max_scaled=max(abs(r[k]-s[k]) for r,s in zip(ra,rb) for k in ['L','U','width','price'])/aa.sigma))
    write_json(out/'rows.json',rows)
    seal(out,dict(seed=seed,draws=64,max_scaled=max(r['max_scaled'] for r in rows),passed=max(r['max_scaled'] for r in rows)<=1e-6,scope='positive engineering fixture; no scientific study'))
