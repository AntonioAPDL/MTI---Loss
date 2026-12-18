"""Small exact-prior K=1 SBC diagnostic; not misspecification validation."""
import numpy as np
from .engines import configured_prior,dpm,generator,truncated_ig
from .distributions import MixtureDraw
from .diagnostics import assess
from .native import workdir


def run(config,replicates=12,retained=200):
    rows=[]
    for domain in ['real','positive']:
        p=configured_prior(config,domain)
        for i in range(replicates):
            g=generator(config['seeds']['sbc'],int(domain=='positive'),i)
            v=float(truncated_ig(g,p.variance_shape,p.variance_scale,p.variance_min,p.variance_max))
            global_mean=p.center+p.global_sd*g.normal()
            m=global_mean+np.sqrt(v/p.mean_precision)*g.normal()
            truth=MixtureDraw([1],[m],[v],domain,p.offset,p.anchor)
            x=m+np.sqrt(v)*g.normal(size=8)
            x=p.offset+p.anchor*(np.exp(x) if domain=='positive' else x)
            seed=int(g.bit_generator.random_raw())
            fit=dpm(x,draws=retained,warmup=200,chains=4,K=1,domain=domain,prior=p,seed=seed)
            diagnostic=assess(fit['trace'][...,:3],['mu','sigma','cdf_data_median'],workdir()/'sbc'/f'{domain}-{i}')
            samples=np.array([[d.mu,float(d.cdf(p.offset+p.anchor))] for d in fit['draws']])
            targets=[truth.mu,float(truth.cdf(p.offset+p.anchor))]
            for j,target in enumerate(targets):
                below=int((samples[:,j]<target).sum());ties=int((samples[:,j]==target).sum())
                rank=below+int(g.integers(ties+1))
                rows.append(dict(domain=domain,dataset=i,target=['mean','CDF_at_anchor'][j],
                                 rank=rank,posterior_draws=len(samples),rank_fraction=rank/(len(samples)+1),
                                 seed=seed,scope='K=1 exact-prior diagnostic, dependent posterior draws; small panel'))
                rows[-1]['state_diagnostic_passed']=diagnostic['passed']
    return rows
