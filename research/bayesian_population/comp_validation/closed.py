"""Centered endpoint cache for fixed closed actions, with direct adjudication."""
import numpy as np
from scipy.special import ndtr
from ..distributions import WeightedDraw,MixtureDraw,normal_mass
from ..decisions import observed_menu,feasibility_bounds,batch_mcse


def endpoint_cache(draw,endpoints):
    x=np.asarray(endpoints,float)
    if x.ndim!=1 or not len(x) or not np.isfinite(x).all() or np.any(np.diff(x)<=0):raise ValueError('sorted unique finite endpoints required')
    if isinstance(draw,WeightedDraw):
        w=draw.w.astype(np.longdouble);z=draw.x.astype(np.longdouble)-np.longdouble(draw.mu)
        P=np.r_[np.longdouble(0),np.cumsum(w)];H=np.r_[np.longdouble(0),np.cumsum(w*z)]
        lo=np.searchsorted(draw.x,x,'left');hi=np.searchsorted(draw.x,x,'right')
        return dict(p_left=P[lo],p_right=P[hi],h_left=H[lo],h_right=H[hi])
    if not isinstance(draw,MixtureDraw):raise ValueError('supported population required')
    z=draw._coordinate(x)[:,None];a=(z-draw.loc)/draw.sd;p=ndtr(a)
    if draw.domain=='real':
        mu=np.sum(draw.weights.astype(np.longdouble)*draw.loc.astype(np.longdouble))
        h=(draw.loc-mu)*p-draw.sd*np.exp(-a*a/2)/np.sqrt(2*np.pi)
    else:
        means=np.exp(draw.loc+draw.variance/2);mu=np.sum(draw.weights.astype(np.longdouble)*means.astype(np.longdouble))
        h=(means-mu)*p-means*normal_mass(a-draw.sd,a)
    P=np.sum(p*draw.weights,axis=1,dtype=np.longdouble)
    H=draw.scale*np.sum(h*draw.weights,axis=1,dtype=np.longdouble)
    return dict(p_left=P,p_right=P,h_left=H,h_right=H)


def evaluate(draw,intervals,c=.9,eta=.1):
    bands=np.asarray(intervals,float)
    if (bands.ndim!=2 or bands.shape[1]!=2 or not np.isfinite(bands).all() or np.any(bands[:,0]>bands[:,1]) or not 0<c<1 or not np.isfinite(eta) or eta<0):raise ValueError('valid closed menu required')
    endpoints=np.unique(bands);cache=endpoint_cache(draw,endpoints);indices=np.searchsorted(endpoints,bands)
    p=cache['p_right'][indices[:,1]]-cache['p_left'][indices[:,0]]
    h=cache['h_right'][indices[:,1]]-cache['h_left'][indices[:,0]]
    delta=np.divide(h,p,out=np.full_like(h,np.nan),where=p>0)
    p=np.asarray(p,float);delta=np.asarray(delta,float)
    if np.any(p<0):raise ArithmeticError('negative cached mass')
    ambiguity=(abs(p-c)<=1e-12)|(abs(abs(delta)-eta*draw.sigma)<=1e-10*draw.sigma)
    # Threshold-adjacent actions receive conservative unknown bounds; do not
    # manufacture a yes/no from cancellation or rounded equality.
    success=(p>=c)&(p>0)&(abs(delta)<=eta*draw.sigma)
    lower=success&~ambiguity;upper=success|ambiguity
    if draw.metadata.get('model')=='DP':
        lo,hi,_,_=feasibility_bounds(draw,bands[:,0],bands[:,1],c,eta)
        lower=lower&lo;upper=upper|hi
    return dict(mass=p,displacement=delta,lower=lower,upper=upper,ambiguous=ambiguity)


def probability(draws,intervals,c=.9,eta=.1,chains=None):
    if chains is not None and (not isinstance(chains,int) or chains<1):raise ValueError('positive chain count required')
    if not draws:raise ValueError('nonempty bank required')
    if chains is None and any(d.metadata.get('model')=='DPM' for d in draws):raise ValueError('dependent draw chains required')
    lower=[];upper=[];ambiguous=[]
    for d in draws:
        r=evaluate(d,intervals,c,eta);lower.append(r['lower']);upper.append(r['upper']);ambiguous.append(r['ambiguous'])
    lo=np.asarray(lower);hi=np.asarray(upper);mid=(lo+hi.astype(float))/2
    se=batch_mcse(mid,chains) if chains else mid.std(axis=0,ddof=1)/np.sqrt(len(mid))
    return dict(lower=lo.mean(axis=0),upper=hi.mean(axis=0),mcse=se,ambiguous_count=np.asarray(ambiguous).sum(axis=0),
                scope='fixed-bank numerical evaluation; original posterior/decision quality gate remains required')
