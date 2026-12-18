"""Explicit guarded diagnostic quantile repair; MTI optimizer is unchanged.

Native quantile coordinate enclosures can pass while their representative's
probability residual exceeds the separately registered2e-14 check. Retain the
native result if it passes; otherwise solve the same CDF with an independent
bracketed root, with no relaxation of the probability check.
"""
import numpy as np
from scipy.special import ndtr,ndtri
from scipy.optimize import brentq
from ..comp_validation.native import quantiles as native_quantiles
COUNTS={'repairs':0,'calls':0}


def quantiles(d,probs):
    probs=np.asarray(probs,float)
    COUNTS['calls']+=1
    try:return native_quantiles(d,probs)
    except ArithmeticError as native_error:
        COUNTS['repairs']+=1
        result=[]
        for p in probs.ravel():
            if not 0<p<1:raise ValueError('diagnostic quantiles require interior probabilities')
            zq=d.loc+np.sqrt(d.variance)*ndtri(p);a=float(min(zq));b=float(max(zq))
            def error(z):
                if p>.5:return float((1-p)-ndtr((d.loc-z)/d.sd)@d.weights)
                return float(ndtr((z-d.loc)/d.sd)@d.weights-p)
            for _ in range(64):
                if error(a)<=0:break
                a=np.nextafter(a,-np.inf)
            for _ in range(64):
                if error(b)>=0:break
                b=np.nextafter(b,np.inf)
            if error(a)>0 or error(b)<0:raise ArithmeticError('independent quantile bracket unresolved') from native_error
            z=a if a==b else brentq(error,a,b,xtol=np.nextafter(0.,1.),rtol=8*np.finfo(float).eps,maxiter=512)
            x=d.offset+d.scale*(np.exp(z) if d.domain=='positive' else z)
            physical_z=np.log((x-d.offset)/d.scale) if d.domain=='positive' else (x-d.offset)/d.scale
            residual=error(physical_z);tol=min(2e-14,2e-12*min(p,1-p))
            if not np.isfinite(x) or abs(residual)>tol:raise ArithmeticError('independent quantile probability residual unresolved') from native_error
            lower=d.offset+d.scale*(np.exp(a) if d.domain=='positive' else a)
            upper=d.offset+d.scale*(np.exp(b) if d.domain=='positive' else b)
            result.append([x,lower,upper,residual])
        return np.asarray(result).reshape(probs.shape+(4,))
