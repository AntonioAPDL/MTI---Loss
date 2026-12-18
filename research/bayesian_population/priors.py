"""Analytic prior moments plus reproducible prior predictive diagnostics."""
from dataclasses import asdict
from scipy.integrate import quad
from scipy.stats import invgamma
import numpy as np
from .engines import Prior, truncated_ig, generator
from .distributions import MixtureDraw


def predictive_moment(prior,domain,order):
    p=prior
    if order not in (1,2,4):raise ValueError('orders 1,2,4 implemented')
    norm=invgamma.cdf(p.variance_max,p.variance_shape,scale=p.variance_scale)-invgamma.cdf(p.variance_min,p.variance_shape,scale=p.variance_scale)
    def expectation(f):
        return quad(lambda v:f(v)*invgamma.pdf(v,p.variance_shape,scale=p.variance_scale),
                    p.variance_min,p.variance_max,epsabs=1e-10,epsrel=1e-9,limit=300)[0]/norm
    if domain=='positive':
        if p.offset!=0:raise ValueError('analytic shifted lognormal moments not implemented here')
        a=order*order*(1+1/p.mean_precision)/2
        return p.anchor**order*np.exp(order*p.center+order*order*p.global_sd**2/2)*expectation(lambda v:np.exp(a*v))
    center=p.offset+p.anchor*p.center
    def variance(v):return p.anchor**2*(p.global_sd**2+(1+1/p.mean_precision)*v)
    if order==1:return center
    if order==2:return center*center+expectation(variance)
    return center**4+6*center*center*expectation(variance)+3*expectation(lambda v:variance(v)**2)


def prior_predictive(prior=None,domain='positive',draws=128,K=20,seed=1):
    p=prior or Prior();g=generator(seed);rows=[]
    for j in range(draws):
        v=truncated_ig(g,np.full(K,p.variance_shape),np.full(K,p.variance_scale),p.variance_min,p.variance_max)
        global_mean=p.center+p.global_sd*g.normal()
        m=global_mean+g.normal(size=K)*np.sqrt(v/p.mean_precision)
        sticks=g.beta(1.,p.alpha,size=K-1)
        w=np.r_[sticks,1.]*np.r_[1.,np.cumprod(1-sticks)]
        d=MixtureDraw(w,m,v,domain,p.offset,p.anchor)
        t=p.offset+10*p.anchor
        q=d.quantile([.99,.999])
        rows.append(dict(draw=j,mu=d.mu,sd=d.sigma,Q99=float(q[0]),Q999=float(q[1]),
                         tail_mass=float(d.survival(t)),tail_first_moment=float(d.mu-d.partial_moment(t,1)),
                         terminal_weight=float(w[-1])))
    return dict(prior=asdict(p),domain=domain,seed=int(seed),draws=draws,
                analytic_predictive_moments={str(j):predictive_moment(p,domain,j) for j in (1,2,4)},
                moment_statement='finite by bounded variance and proper Gaussian location; not a tail-recovery guarantee',rows=rows)
