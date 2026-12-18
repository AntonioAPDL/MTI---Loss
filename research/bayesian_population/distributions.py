"""Population draws in caller units, including closed endpoint conventions."""
from math import comb
import numpy as np
from scipy.special import ndtr, ndtri, log_ndtr


def sample_input(x, domain='real'):
    x = np.asarray(x, float)
    if (x.ndim != 1 or len(x) < 2 or not np.isfinite(x).all()
            or np.ptp(x) == 0 or domain not in ('real', 'positive')
            or (domain == 'positive' and (x <= 0).any())):
        raise ValueError('nonconstant finite sample of length>=2 in declared domain required')
    return x


def normal_mass(a, b):
    """Phi(b)-Phi(a), choosing the small tail before subtracting."""
    a, b = np.broadcast_arrays(a, b)
    if np.any(a > b):
        raise ValueError('reversed interval')
    la = log_ndtr(np.where(a >= 0, -b, a))
    lb = log_ndtr(np.where(a >= 0, -a, b))
    with np.errstate(invalid='ignore'):
        mass = np.exp(lb) * (-np.expm1(la - lb))
    return np.where(a == b, 0., mass)


class WeightedDraw:
    """Discrete law; exact ties are collapsed by summing their positive masses."""
    def __init__(self, x, weights, metadata=None):
        x, w = np.asarray(x, float), np.asarray(weights, np.longdouble)
        if (x.ndim != 1 or x.size < 1 or w.shape != x.shape
                or not np.isfinite(x).all() or not np.isfinite(w).all()
                or (w <= 0).any()):
            raise ValueError('finite support and strictly positive masses required')
        self.x, inv = np.unique(x, return_inverse=True)
        mass = np.zeros(len(self.x), np.longdouble)
        np.add.at(mass, inv, w)
        self.w = np.asarray(mass / mass.sum(), float)
        self.p = np.r_[0., np.cumsum(self.w)]; self.p[-1] = 1.
        centered = self.x - self.x[0]
        mid = np.dot(self.w, centered)
        self.mu = float(self.x[0] + mid)
        self.sigma = float(np.sqrt(np.dot(self.w, (centered - mid)**2)))
        self.h = np.r_[0., np.cumsum(self.w * self.x)]
        self.metadata = dict(metadata or {})

    def cdf(self, x):
        return self.p[np.searchsorted(self.x, x, side='right')]

    def quantile(self, p):
        p = np.asarray(p, float)
        if not np.isfinite(p).all() or ((p < 0) | (p > 1)).any():
            raise ValueError('probabilities must lie in [0,1]')
        return self.x[np.minimum(np.searchsorted(self.p[1:], p, side='left'), len(self.x)-1)]

    def integrated_quantile(self, p):
        return np.interp(p, self.p, self.h)

    def partial_moment(self, x, k=1):
        if k not in (0, 1, 2):
            raise ValueError('moment order 0,1,2 only')
        h = np.r_[0., np.cumsum(self.w * self.x**k)]
        return h[np.searchsorted(self.x, x, side='right')]

    def interval_raw(self, lower, upper, k=0):
        lo, hi = np.broadcast_arrays(np.asarray(lower, float), np.asarray(upper, float))
        if (lo > hi).any() or np.isnan(lo).any() or np.isnan(hi).any():
            raise ValueError('valid ordered endpoints required')
        if k not in (0, 1, 2):
            raise ValueError('moment order 0,1,2 only')
        h = np.r_[np.longdouble(0), np.cumsum(self.w.astype(np.longdouble) * self.x**k)]
        return np.asarray(h[np.searchsorted(self.x, hi, side='right')]
                          - h[np.searchsorted(self.x, lo, side='left')], float)

    def closed_interval_stats(self, lower, upper):
        return interval_stats(self, lower, upper)


class MixtureDraw:
    """Gaussian or shifted/scaled lognormal mixture, actual density per draw.

    Kernel coordinate Z is normal(loc,variance). X=offset+scale*Z for real
    support, X=offset+scale*exp(Z) for positive support. No pseudo-observations.
    """
    def __init__(self, weights, loc, variance, domain='real', offset=0., scale=1., metadata=None):
        self.weights, self.loc, self.variance = [np.asarray(v, float) for v in (weights, loc, variance)]
        if (self.weights.ndim != 1 or not self.weights.size
                or self.loc.shape != self.weights.shape or self.variance.shape != self.weights.shape
                or not all(np.isfinite(v).all() for v in (self.weights, self.loc, self.variance))
                or (self.weights < 0).any() or abs(self.weights.sum()-1) > 1e-12
                or (self.variance <= 0).any() or domain not in ('real', 'positive')
                or not np.isfinite([offset, scale]).all() or scale <= 0):
            raise ValueError('invalid mixture parameters')
        self.weights = self.weights / self.weights.sum()
        keep=self.weights>0
        self.weights,self.loc,self.variance=self.weights[keep],self.loc[keep],self.variance[keep]
        self.domain, self.offset, self.scale = domain, float(offset), float(scale)
        self.sd = np.sqrt(self.variance)
        with np.errstate(over='raise', invalid='raise'):
            means = self.loc if domain == 'real' else np.exp(self.loc + self.variance/2)
            variances = self.variance if domain == 'real' else np.exp(2*self.loc+self.variance)*np.expm1(self.variance)
            self.mu = float(offset + scale * (self.weights @ means))
            self.sigma = float(scale * np.sqrt(self.weights @ (variances+(means-self.weights@means)**2)))
        if not np.isfinite([self.mu, self.sigma]).all() or self.sigma <= 0:
            raise ArithmeticError('nonfinite or zero mixture moments')
        self.metadata = dict(metadata or {})

    def _coordinate(self, x):
        z = (np.asarray(x, float)-self.offset)/self.scale
        if self.domain == 'positive':
            with np.errstate(divide='ignore', invalid='ignore'):
                z = np.where(z > 0, np.log(z), -np.inf)
        return z

    def cdf(self, x):
        z = self._coordinate(x)
        return ndtr((z[..., None]-self.loc)/self.sd) @ self.weights

    def survival(self, x):
        z = self._coordinate(x)
        return ndtr((self.loc-z[..., None])/self.sd) @ self.weights

    def density(self, x):
        x = np.asarray(x, float); z = self._coordinate(x)
        f = np.exp(-.5*((z[..., None]-self.loc)/self.sd)**2) / (self.sd*np.sqrt(2*np.pi))
        out = (f @ self.weights) / self.scale
        if self.domain == 'positive':
            out = np.divide(out, (x-self.offset)/self.scale, out=np.zeros_like(out), where=x>self.offset)
        return out

    def quantile(self, p):
        p = np.asarray(p, float)
        if not np.isfinite(p).all() or ((p < 0) | (p > 1)).any():
            raise ValueError('probabilities must lie in [0,1]')
        shape = p.shape; pv = p.ravel(); out = np.empty_like(pv)
        ok = (pv > 0) & (pv < 1); t = pv[ok]
        z = self.loc + ndtri(t[:, None])*self.sd
        low, high = z.min(axis=1), z.max(axis=1)
        if len(self.weights) == 1:
            val = low
        else:
            val=z@self.weights
            done=np.zeros(len(t),bool)
            for _ in range(80):
                zz=(val[:,None]-self.loc)/self.sd
                error=np.where(t>.5,(1-t)-ndtr(-zz)@self.weights,
                               ndtr(zz)@self.weights-t)
                density=(np.exp(-zz*zz/2)/(self.sd*np.sqrt(2*np.pi)))@self.weights
                # An overflowing Newton step selects the existing bracketed
                # fallback; it is not an accepted infinite endpoint.
                with np.errstate(over='ignore',invalid='ignore',divide='ignore'):
                    step=np.divide(error,density,out=np.full_like(error,np.inf),where=density>0)
                done |= (abs(step)<=2e-13*(1+abs(val))) & (abs(error)<=2e-14)
                if done.all():break
                low=np.where((error<0)&~done,val,low)
                high=np.where((error>=0)&~done,val,high)
                proposal=val-step
                safe=(proposal>low)&(proposal<high)&np.isfinite(proposal)
                val=np.where(done,val,np.where(safe,proposal,(low+high)/2))
            if not done.all():raise ArithmeticError('mixture quantile inversion unresolved')
        if self.domain == 'positive':
            with np.errstate(over='raise'):
                val = np.exp(val)
        with np.errstate(over='raise',invalid='raise'):
            out[ok] = self.offset+self.scale*val
        if not np.isfinite(out[ok]).all() or (self.domain=='positive' and np.any(out[ok]<=self.offset)):
            raise ArithmeticError('physical quantile not representable')
        # Rounded physical units must still invert the original distribution.
        physical_z=self._coordinate(out[ok])
        zz=(physical_z[:,None]-self.loc)/self.sd
        residual=np.where(t>.5,(1-t)-ndtr(-zz)@self.weights,ndtr(zz)@self.weights-t)
        if np.any(abs(residual)>2e-14):raise ArithmeticError('physical quantile inversion unresolved')
        out[pv == 0] = self.offset if self.domain == 'positive' else -np.inf
        out[pv == 1] = np.inf
        return out.reshape(shape)

    def interval_raw(self, lower, upper, k=0):
        if k not in (0, 1, 2):
            raise ValueError('moment order 0,1,2 only')
        lo, hi = np.broadcast_arrays(np.asarray(lower,float), np.asarray(upper,float))
        if (lo > hi).any() or np.isnan(lo).any() or np.isnan(hi).any():
            raise ValueError('valid ordered endpoints required')
        a, b = self._coordinate(lo)[..., None], self._coordinate(hi)[..., None]
        za, zb = (a-self.loc)/self.sd, (b-self.loc)/self.sd
        p = normal_mass(za, zb)
        if self.domain == 'positive':
            raw = []
            for j in range(k+1):
                with np.errstate(over='raise'):
                    factor = np.exp(j*self.loc+j*j*self.variance/2)
                raw.append(normal_mass(za-j*self.sd, zb-j*self.sd) * factor)
            val = sum(comb(k,j)*self.offset**(k-j)*self.scale**j*raw[j] for j in range(k+1))
        elif k == 0:
            val = p
        else:
            pa = np.exp(-za*za/2)/np.sqrt(2*np.pi)
            pb = np.exp(-zb*zb/2)/np.sqrt(2*np.pi)
            m = self.offset+self.scale*self.loc; s = self.scale*self.sd
            if k == 1:
                val = m*p+s*(pa-pb)
            else:
                za0, zb0 = np.where(np.isfinite(za),za,0), np.where(np.isfinite(zb),zb,0)
                val = (m*m+s*s)*p+2*m*s*(pa-pb)+s*s*(za0*pa-zb0*pb)
        ans = val @ self.weights
        if not np.isfinite(ans).all():
            raise ArithmeticError('nonfinite interval moment')
        return ans

    def partial_moment(self, x, k=1):
        return self.interval_raw(-np.inf, x, k)

    def closed_interval_stats(self, lower, upper):
        return interval_stats(self, lower, upper)


def interval_stats(draw, lower, upper):
    p = draw.interval_raw(lower, upper, 0)
    mean = np.divide(draw.interval_raw(lower, upper, 1), p,
                     out=np.full_like(np.asarray(p), np.nan), where=p>0)
    return dict(mass=p, mean=mean, displacement=mean-draw.mu,
                standardized_displacement=(mean-draw.mu)/draw.sigma if draw.sigma>0 else np.full_like(mean,np.nan))
