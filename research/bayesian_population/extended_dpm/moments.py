"""Deterministic Gaussian quadrature for conditional kernel prior moments."""
from functools import lru_cache
import numpy as np
from scipy.special import roots_legendre, gammainc, gammaincinv
from ..priors import predictive_moment


@lru_cache(maxsize=8)
def variance_rule(p):
    # Integrate on the bounded variance interval. Increasing-order parity is
    # independently checked before posterior reconstruction is qualified.
    t,w=roots_legendre(256);a,b=p.variance_min,p.variance_max
    v=a+(b-a)*(t+1)/2
    from scipy.stats import invgamma
    weight=w*(b-a)/2*invgamma.pdf(v,p.variance_shape,scale=p.variance_scale)
    norm=invgamma.cdf(b,p.variance_shape,scale=p.variance_scale)-invgamma.cdf(a,p.variance_shape,scale=p.variance_scale)
    return v,weight/norm


def conditional_moments(g,p,domain):
    v,w=variance_rule(p);variance=(1+1/p.mean_precision)*v
    if domain=='positive':
        first=float(np.exp(g)*np.dot(w,np.exp(variance/2)))
        second=float(np.exp(2*g)*np.dot(w,np.exp(2*variance)))
    else:
        second=float(g*g+np.dot(w,variance));first=np.sqrt(second)
    # These are numerical estimates. The analytically valid bounded-v envelope
    # is used for Markov residual certificates, not quadrature rounded upward.
    maxvar=(1+1/p.mean_precision)*p.variance_max
    if domain=='positive':return float(np.exp(g+maxvar/2)),float(np.exp(2*g+2*maxvar))
    return float(np.sqrt(g*g+maxvar)),float(g*g+maxvar)
