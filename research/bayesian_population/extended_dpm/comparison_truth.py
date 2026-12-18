"""Scoring-only independent population interval oracles; never imported by fitter."""
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq,minimize_scalar
from scipy.special import ndtr,ndtri
from ..populations import truth,oracle as existing
from ..distributions import MixtureDraw
from ..comp_validation.native import path


@lru_cache(None)
def oracle(law):
    if law in ['normal','heavy','split']:
        result=dict(existing(law));result['price']=max(0.,result['W']-existing(law,float('inf'))['W']);return result
    c=.9;eta=.1
    if law in ['Exp','Below']:
        mu,sd=truth(law,np.array([0.]))[2:]
        def Q(u):
            if u<=0:return 0.
            if u>=1:return float('inf')
            if law=='Exp':return float(-np.log1p(-u))
            if u<=.99:return min(10.,float(-np.log1p(-u*(-np.expm1(-10))/.99)))
            return float(100-np.log((1-u)/.01))
        def A(u):return 0. if u<=0 else mu if u>=1 else float(truth(law,np.array([Q(u)]))[1][0])
        def shift(u):return (A(u+c)-A(u))/c-mu
        a=0. if shift(0)>=-eta*sd else brentq(lambda u:shift(u)+eta*sd,0.,1-c,xtol=1e-15)
        # For u<=.1, right-end density is always below left-end density in
        # these two laws; W'(u)>0 on each support piece, with an upward gap jump
        # in Below. Thus the leftmost feasible window is globally shortest.
        L,U=Q(a),Q(a+c);free=Q(c);return dict(L=L,U=U,W=U-L,mu=mu,sd=sd,start=a,displacement=shift(a),mass=c,eta=eta,price=U-L-free,tie=False,oracle='analytic window integrals + monotone-width root')
    if law!='Mixture':raise ValueError('unregistered scoring law')
    w=np.array([.85,.15]);m=np.array([-.125-np.log(1.45),np.log(4/1.45)-.245]);v=np.array([.25,.49]);s=np.sqrt(v);mu=float(w@np.exp(m+v/2));sd=float(np.sqrt(w@np.exp(2*m+2*v)-mu*mu))
    def Q(u):
        if u<=0:return 0.
        if u>=1:return float('inf')
        candidates=m+s*ndtri(u);z=brentq(lambda z:float(w@ndtr((z-m)/s)-u),float(min(candidates))-1,float(max(candidates))+1,xtol=1e-14)
        return float(np.exp(z))
    def A(u):
        if u<=0:return 0.
        if u>=1:return mu
        q=Q(u);return float((w*np.exp(m+v/2))@ndtr((np.log(q)-m-v)/s))
    def shift(u):return (A(u+c)-A(u))/c-mu
    a=0. if shift(0)>=-eta*sd else brentq(lambda u:shift(u)+eta*sd,0.,1-c,xtol=1e-14)
    b=1-c if shift(1-c)<=eta*sd else brentq(lambda u:shift(u)-eta*sd,0.,1-c,xtol=1e-14)
    def width(u):return Q(u+c)-Q(u)
    def solve(left,right):
        grid=np.linspace(left,right,2001);values=np.array([width(u) for u in grid]);candidates=[(values[0],grid[0]),(values[-1],grid[-1])]
        for i in range(1,len(grid)-1):
            if values[i]<=values[i-1] and values[i]<=values[i+1]:
                r=minimize_scalar(width,bounds=(grid[i-1],grid[i+1]),method='bounded',options={'xatol':1e-14});candidates.append((float(r.fun),float(r.x)))
        return min(candidates)
    W,u=solve(a,b);free,ufree=solve(0,1-c);native=path(MixtureDraw(w,m,v,'positive'),[.1],relative_gap=1e-8)[0]
    if native['status']!='numerical_gap_met' or abs(W-native['width'])>1e-6*sd or abs(free-native['free_width'])>1e-6*sd:raise ArithmeticError('independent/scoring-native population oracle disagreement')
    return dict(L=Q(u),U=Q(u+c),W=W,mu=mu,sd=sd,start=u,displacement=shift(u),mass=c,eta=eta,price=W-free,tie=False,oracle='independent SciPy CDF roots/grid extrema; agreement with native global objective bound')
