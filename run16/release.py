"""Public research entry points for the locked Stage 15 decisions."""
import numpy as np
from certificate import certified
from pilot import posterior,decide
from core import profile

def strict(data,seed):
    """BB decision in the positive n=500 comparison. No population label required."""
    x=np.sort(np.asarray(data,float))
    if x.shape!=(500,) or not np.isfinite(x).all() or x[0]<=0 or not np.all(np.diff(x)>0):
        raise ValueError('requires 500 distinct positive finite readings')
    # BB gains no probability outside the observed range. Exclude the redundant grid.
    B=768
    u,O,_=posterior(x,B,int(seed),0,extended=False)
    L,U,count,step=decide(x,u,O,B)[-1]
    return dict(L=float(L),U=float(U),fallback=step==2,threshold=(.99,.997,None)[step],
                check=None if count<0 else int(count),B=B)
def path(data,seed,B=1000,etas=(0,.05,.10,.15,.2,.3,1)):
    """Common-weight draws. Rows are draws, columns are eta values, last axis uses core.profile."""
    x=np.sort(np.asarray(data,float))
    if x.ndim!=1 or len(x)<3 or not np.isfinite(x).all() or not np.all(np.diff(x)>0) or B<1:
        raise ValueError('use distinct finite data and a positive draw budget')
    # Affine preconditioning for signed or translated data
    span=x[-1]-x[0]
    z=(x-x[0])/span
    def fit(w):
        y=np.array([profile(z,w,.9,e) for e in etas])
        y[:,[0,1,4,5,9]]=y[:,[0,1,4,5,9]]*span+x[0]
        y[:,[2,6,7,10]]*=span
        return y
    g=np.random.default_rng(seed)
    return dict(eta=etas,empirical=fit(np.ones(len(z))),draws=np.array([fit(g.exponential(size=len(x))) for j in range(B)]))
