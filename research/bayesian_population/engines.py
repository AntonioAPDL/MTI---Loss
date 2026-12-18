"""Independent BB/DP draws and blocked Gibbs for a bounded-variance DPM.

Conditional algebra follows the pinned MIT legacy implementation; new code
uses fixed proper priors, a consistent truncated IG family and explicit units.
"""
from dataclasses import dataclass, asdict
import hashlib
import numpy as np
from scipy.special import logsumexp, gammainc, gammaincc, gammaincinv, gammainccinv
from scipy.stats import norm, lognorm, beta
from .distributions import WeightedDraw, MixtureDraw, sample_input


@dataclass(frozen=True)
class Prior:
    center: float = 0.
    global_sd: float = 2.
    mean_precision: float = .25
    variance_shape: float = 3.
    variance_scale: float = .25
    variance_min: float = .0009
    variance_max: float = 4.
    alpha: float = 1.
    anchor: float = 1.
    offset: float = 0.

    def __post_init__(self):
        vals = list(asdict(self).values())
        if (not np.isfinite(vals).all() or self.global_sd < 0
                or min(self.mean_precision, self.variance_shape, self.variance_scale,
                       self.variance_min, self.alpha, self.anchor) <= 0
                or self.variance_max <= self.variance_min):
            raise ValueError('proper finite prior parameters required')

    def transformed(self, shift, scale):
        if not np.isfinite([shift,scale]).all() or scale <= 0:
            raise ValueError('positive affine scale required')
        p = asdict(self); p.update(offset=shift+scale*self.offset, anchor=scale*self.anchor)
        return Prior(**p)


def generator(seed, *coordinates):
    return np.random.Generator(np.random.PCG64(np.random.SeedSequence([int(seed), *map(int,coordinates)])))


def configured_prior(config,domain,variant='primary'):
    p=dict(config['priors']['primary'])
    p.update(config['priors'].get('domain_overrides',{}).get(domain,{}))
    if variant!='primary':p.update(config['priors'][variant])
    return Prior(**p)


def bb(data, draws=1000, seed=1):
    x = sample_input(data)
    if not isinstance(draws,int) or draws < 1:
        raise ValueError('positive draw count required')
    g = generator(seed)
    return [WeightedDraw(x, g.exponential(size=len(x)),
                         {'model':'BB','draw':j,'chain':None,'seed':int(seed),'approximation':'none'})
            for j in range(draws)]


def direct_dp(data, draws=1000, seed=1, domain='real', concentration=1.,
              anchor=1., offset=0., base_sd=None, residual_mass=1e-12,
              absolute_moment_error=1e-8, moment_risk_per_draw=1e-8, atom_cap=2048):
    x = sample_input(data,domain)
    if (not isinstance(draws,int) or draws < 1 or concentration <= 0 or anchor <= 0
            or not 0 < residual_mass < 1 or not 0 < moment_risk_per_draw < 1
            or absolute_moment_error <= 0 or atom_cap < 1
            or not np.isfinite([residual_mass,absolute_moment_error,moment_risk_per_draw]).all()):
        raise ValueError('invalid direct DP controls')
    sd = (1. if domain=='positive' else 2.) if base_sd is None else base_sd
    if sd <= 0 or not np.isfinite([sd,concentration,anchor,offset]).all():
        raise ValueError('invalid fixed base')
    if domain=='positive' and offset != 0:
        raise ValueError('direct-DP positive base currently requires zero offset')
    base = lognorm(s=sd,scale=anchor) if domain=='positive' else norm(loc=offset,scale=anchor*sd)
    eabs = base.mean() if domain=='positive' else base.expect(lambda z:abs(z))
    e2 = base.moment(2)
    result=[]
    for j in range(draws):
        # Per-draw streams preserve the same atoms/weights when refining the
        # stopping tolerance; extra tail simulation cannot shift later draws.
        g=generator(seed,j)
        top = g.dirichlet(np.r_[concentration,np.ones(len(x))])
        r = float(top[0]); atoms=[]; weights=[]
        # Conditional expectations/Markov bounds refer to actual omitted mass
        # in the posterior draw, including its top-level base coefficient.
        while (r > residual_mass or 2*r*eabs/moment_risk_per_draw > absolute_moment_error
               or 2*r*e2/moment_risk_per_draw > absolute_moment_error):
            if len(atoms) == atom_cap:
                raise ArithmeticError('DP atom cap: moment bounds unresolved')
            v = g.beta(1.,concentration)
            weights.append(r*v); atoms.append(float(base.ppf(g.random())))
            r *= 1-v
        kept = 1-r
        d = WeightedDraw(np.r_[x,atoms], np.r_[top[1:],weights],
             {'model':'DP','draw':j,'chain':None,'seed':int(seed),
              'approximation':'normalized retained atoms; residual bounds carried separately',
              'residual_mass':r,'first_moment_bound':2*r*eabs/moment_risk_per_draw,
              'second_moment_bound':2*r*e2/moment_risk_per_draw,
              'moment_risk':moment_risk_per_draw,'kept_mass':kept,
              'base':{'domain':domain,'sd':sd,'anchor':anchor,'offset':offset},
              'concentration':concentration,'extra_atoms':len(atoms)})
        result.append(d)
    return result


def dp_content_probability(data, lower, upper, c=.9, concentration=1.,
                           domain='real', anchor=1., base_sd=None):
    x = sample_input(data,domain)
    if lower > upper or not 0<c<1 or concentration<=0:
        raise ValueError('invalid content query')
    sd = (1. if domain=='positive' else 2.) if base_sd is None else base_sd
    base = lognorm(s=sd,scale=anchor) if domain=='positive' else norm(scale=anchor*sd)
    h = base.cdf(upper)-base.cdf(lower)
    k = int(((x>=lower)&(x<=upper)).sum())
    a,b = k+concentration*h,len(x)-k+concentration*(1-h)
    return dict(shape1=a,shape2=b,mean=a/(a+b),variance=a*b/((a+b)**2*(a+b+1)),probability=beta.sf(c,a,b))


def truncated_ig(g, shape, rate, low, high):
    """Gamma precision inversion, with log-concave tail rejection if CDF underflows."""
    a,b = np.broadcast_arrays(np.asarray(shape,float),np.asarray(rate,float))
    out = np.empty_like(a)
    for index in np.ndindex(a.shape):
        aa,bb = a[index],b[index]
        if aa <= 0 or bb <= 0 or not np.isfinite([aa,bb]).all() or not 0<low<high:
            raise ValueError('positive finite IG parameters and bounds required')
        l,u = bb/high,bb/low
        pl,pu = gammainc(aa,l),gammainc(aa,u)
        sl,su = gammaincc(aa,l),gammaincc(aa,u)
        if pl < .5 and pu-pl > 1e-14:
            t = gammaincinv(aa,pl+(pu-pl)*g.random())
        elif sl-su > 1e-14:
            t = gammainccinv(aa,su+(sl-su)*g.random())
        else:
            mode=aa-1
            if l > mode:
                edge=l; rate_e=1-max(mode,0)/l; direction=1.
            elif u < mode:
                edge=u; rate_e=mode/u-1; direction=-1.
            else:
                raise ArithmeticError('unresolved central truncated Gamma interval')
            for _ in range(100000):
                distance=-np.log1p(-g.random()*(-np.expm1(-rate_e*(u-l))))/rate_e
                t=edge+direction*distance
                log_accept=mode*np.log(t/edge)-(t-edge)+rate_e*distance
                if np.log(g.random()) <= log_accept:
                    break
            else:
                raise ArithmeticError('truncated Gamma rejection cap')
        out[index] = bb/t
    return out


def component_posterior(values, labels, K, global_mean, prior):
    n=np.bincount(labels,minlength=K).astype(float)
    sums=np.bincount(labels,weights=values,minlength=K)
    means=np.divide(sums,n,out=np.zeros(K),where=n>0)
    ss=np.bincount(labels,weights=(values-means[labels])**2,minlength=K)
    k=prior.mean_precision+n
    m=(prior.mean_precision*global_mean+sums)/k
    a=prior.variance_shape+n/2
    b=prior.variance_scale+ss/2+prior.mean_precision*n*(means-global_mean)**2/(2*k)
    if not all(np.isfinite(v).all() for v in (n,k,m,a,b)):
        raise ArithmeticError('component sufficient statistics exceed numeric range')
    return n,k,m,a,b


def collapsed_global_posterior(n,sums,variance,prior):
    """Gaussian global-location conditional with component locations integrated."""
    n,sums,variance=[np.asarray(v,float) for v in (n,sums,variance)]
    if (n.ndim!=1 or sums.shape!=n.shape or variance.shape!=n.shape or np.any(n<0) or np.any(variance<=0) or not all(np.isfinite(v).all() for v in [n,sums,variance])):
        raise ValueError('valid allocation sufficient statistics required')
    if prior.global_sd==0:return prior.center,0.
    k=prior.mean_precision+n
    precision=1/prior.global_sd**2+np.sum(prior.mean_precision*n/k/variance)
    canonical=prior.center/prior.global_sd**2+np.sum(prior.mean_precision*sums/k/variance)
    if not np.isfinite([precision,canonical]).all() or precision<=0:raise ArithmeticError('global conditional exceeds numeric range')
    return float(canonical/precision),float(1/precision)


def dpm(data, draws=1000, warmup=1000, chains=4, K=20, seed=1,
        domain='real', prior=None, diagnostic_state=False, global_update='conditional', chain_offset=0):
    """Finite stick approximation; diagnostics are separate and mandatory for use.

    Returns parameter arrays [chain,draw,component], actual distribution draws,
    trace and complete controls. No automatic convergence assertion or fallback.
    """
    # A shifted lognormal's physical support begins at prior.offset, which
    # may be negative after an authorized affine unit transformation.
    x=sample_input(data,'real' if domain=='positive' else domain); p=prior or Prior()
    if not isinstance(chain_offset,int) or chain_offset<0:raise ValueError('nonnegative chain offset required')
    if global_update not in ('conditional','collapsed'):raise ValueError('unknown global-location update')
    if any(not isinstance(v,int) or v<1 for v in (draws,chains,K)) or warmup<0:
        raise ValueError('invalid MCMC counts')
    z=(x-p.offset)/p.anchor
    if domain=='positive':
        if (z<=0).any():raise ValueError('data outside declared transformed support')
        z=np.log(z)
    W=np.empty((chains,draws,K)); M=np.empty_like(W); V=np.empty_like(W)
    trace=np.empty((chains,draws,4)); populations=[]
    extra=np.empty((chains,draws,5)) if diagnostic_state else None
    allocation_counts=np.empty((chains,draws,K),int) if diagnostic_state else None
    for chain in range(chains):
        g=generator(seed,chain+chain_offset)
        global_mean=p.center+p.global_sd*g.normal()
        variance=truncated_ig(g,np.full(K,p.variance_shape),np.full(K,p.variance_scale),p.variance_min,p.variance_max)
        means=global_mean+np.sqrt(variance/p.mean_precision)*g.normal(size=K)
        weights=np.ones(K)/K
        for iteration in range(warmup+draws):
            lp=np.log(weights)[None,:]-.5*(np.log(2*np.pi*variance)+(z[:,None]-means)**2/variance)
            prob=np.exp(lp-logsumexp(lp,axis=1)[:,None])
            labels=(g.random(len(z))[:,None]>np.cumsum(prob,axis=1)).sum(axis=1)
            if (labels>=K).any():raise ArithmeticError('allocation normalization failure')
            n,k,m,a,b=component_posterior(z,labels,K,global_mean,p)
            variance=truncated_ig(g,a,b,p.variance_min,p.variance_max)
            if global_update=='collapsed':
                sums=np.bincount(labels,weights=z,minlength=K)
                center,global_variance=collapsed_global_posterior(n,sums,variance,p)
                global_mean=center+(g.normal()*np.sqrt(global_variance) if global_variance>0 else 0.)
                m=(p.mean_precision*global_mean+sums)/k
            means=m+np.sqrt(variance/k)*g.normal(size=K)
            if K>1:
                sticks=g.beta(1+n[:-1],p.alpha+np.cumsum(n[::-1])[::-1][1:])
                if (sticks>=1).any():raise ArithmeticError('numerically degenerate stick')
                weights=np.r_[sticks,1.]*np.r_[1.,np.cumprod(1-sticks)]
            if p.global_sd>0 and global_update=='conditional':
                precision=1/p.global_sd**2+p.mean_precision*np.sum(1/variance)
                center=(p.center/p.global_sd**2+p.mean_precision*np.sum(means/variance))/precision
                global_mean=center+g.normal()/np.sqrt(precision)
            if iteration>=warmup:
                j=iteration-warmup
                W[chain,j],M[chain,j],V[chain,j]=weights,means,variance
                d=MixtureDraw(weights,means,variance,domain,p.offset,p.anchor,
                     {'model':'DPM','chain':chain+chain_offset,'draw':j,'K':K,'seed':int(seed),
                      'terminal_weight':float(weights[-1]),'approximation':'last stick = 1',
                      'prior':asdict(p),'response_likelihood':True})
                populations.append(d)
                # Permutation-invariant state summaries; functional summaries
                # must be added by the path runner before any acceptance gate.
                trace[chain,j]=d.mu,d.sigma,d.cdf(np.median(x)),weights[-1]
                if diagnostic_state:
                    second=means**2+variance if domain=='real' else np.exp(2*means+2*variance)
                    raw_second=weights@second
                    extra[chain,j]=global_mean,np.count_nonzero(n),(weights*second)[n==0].sum()/raw_second,variance[n>0].max(),weights[n==0].sum()
                    allocation_counts[chain,j]=n
    digest=hashlib.sha256(W.tobytes()+M.tobytes()+V.tobytes()).hexdigest()
    return dict(draws=populations,weights=W,location=M,variance=V,trace=trace,
                sampler_states=extra,allocation_counts=allocation_counts,
                metadata={'model':'DPM','seed':int(seed),'prior':asdict(p),'domain':domain,
                          'K':K,'warmup':warmup,'retained':draws,'chains':chains,
                          'chain_offset':chain_offset,'global_update':global_update,'parameter_sha256':digest,'diagnostics_status':'not yet checked'})
