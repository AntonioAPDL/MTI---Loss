"""Independent high-precision bounded-prior audit; no outcome-based selection."""
import json,time
from dataclasses import asdict
from pathlib import Path
import mpmath as mp
import numpy as np
from ..engines import configured_prior,generator,truncated_ig
from ..priors import predictive_moment
from ..distributions import MixtureDraw
from ..storage import write_json
from .native import build,path
from .resources import config,directory


def exact_positive_moment(p,j):
    with mp.workdps(60):
        a,b=mp.mpf(str(p.variance_shape)),mp.mpf(str(p.variance_scale))
        lo,hi=mp.mpf(str(p.variance_min)),mp.mpf(str(p.variance_max))
        cuts=sorted(set([lo,hi]+[mp.mpf(str(x)) for x in [.005,.02,.05,.1,.25,.5,1,2] if p.variance_min<x<p.variance_max]))
        density=lambda v:v**(-a-1)*mp.exp(-b/v)
        den=mp.quad(density,cuts)
        exponent=mp.mpf(j*j)*(1+1/mp.mpf(str(p.mean_precision)))/2
        integral=mp.quad(lambda v:mp.exp(exponent*v)*density(v),cuts)/den
        value=mp.mpf(str(p.anchor))**j*mp.exp(j*p.center+mp.mpf(j*j)*mp.mpf(str(p.global_sd))**2/2)*integral
        def tail(t,order):
            def fun(v):
                variance=mp.mpf(str(p.global_sd))**2+(1+1/mp.mpf(str(p.mean_precision)))*v
                z=(mp.log(mp.mpf(t)/p.anchor)-p.center-order*variance)/mp.sqrt(variance)
                return mp.mpf(str(p.anchor))**order*mp.exp(order*p.center+order**2*variance/2)*mp.erfc(z/mp.sqrt(2))/2*density(v)
            return mp.quad(fun,cuts)/den
        return str(value),{f'{name}_{t}':float(tail(t,k)) for t in [10,100] for name,k in [('mass',0),('first_moment',1)]}


def run():
    build();c=config();old=json.loads((Path(__file__).resolve().parents[1]/'config.json').read_text());out=directory()/'prior';out.mkdir();rows=[];paths=[]
    for variant_id,variant in enumerate(['primary','stronger','weaker']):
        for domain_id,domain in enumerate(['real','positive']):
            p=configured_prior(old,domain,variant);moments={};tail={}
            for j in [1,2,4]:
                ordinary=predictive_moment(p,domain,j)
                if domain=='positive':
                    precise,tail=exact_positive_moment(p,j);relative=abs(float(precise)-ordinary)/max(abs(ordinary),1e-100)
                else:precise=None;relative=None
                moments[str(j)]=dict(scipy=ordinary,mpmath60=precise,relative_error=relative)
            g=generator(c['engineering_seed'],72,variant_id,domain_id);K=20;params=[];summaries=[]
            for j in range(8):
                variance=truncated_ig(g,np.full(K,p.variance_shape),np.full(K,p.variance_scale),p.variance_min,p.variance_max)
                global_mean=p.center+p.global_sd*g.normal();location=global_mean+g.normal(size=K)*np.sqrt(variance/p.mean_precision)
                sticks=g.beta(1,p.alpha,K-1);weights=np.r_[sticks,1.]*np.r_[1.,np.cumprod(1-sticks)]
                d=MixtureDraw(weights,location,variance,domain,p.offset,p.anchor);params.append([weights,location,variance]);q=d.quantile([.5,.99,.999])
                start=time.perf_counter()
                try:
                    r=path(d,c['etas']);numerical=all(a['status']=='numerical_gap_met' for a in r)
                    paths.append(dict(variant=variant,domain=domain,draw=j,numerical_passed=numerical,widths=[a['width'] for a in r],prices=[a['price'] for a in r],etas=c['etas'],seconds=time.perf_counter()-start))
                except ArithmeticError as exc:paths.append(dict(variant=variant,domain=domain,draw=j,numerical_passed=False,error=repr(exc),seconds=time.perf_counter()-start))
                summaries.append(dict(mu=d.mu,sigma=d.sigma,median=float(q[0]),Q99=float(q[1]),Q999=float(q[2]),mass_above10=float(d.survival(10)),tail_first10=float(d.mu-d.partial_moment(10,1))))
            np.savez_compressed(out/f'{variant}-{domain}.npz',parameters=np.asarray(params))
            row=dict(variant=variant,domain=domain,prior=asdict(p),moments=moments,analytic_tail=tail,prior_draws=8,draw_summaries=summaries,
                     interpretation='predata reference only; finite moments and 8 draws do not establish scientific plausibility')
            rows.append(row);print(dict(variant=variant,domain=domain,moments=moments,tail=tail),flush=True)
    write_json(out/'results.json',rows);write_json(out/'paths.json',paths)
