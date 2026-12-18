"""Exact finite-input closed-event enclosures, including DP omitted moments.

Rational intervals enclose mass, retained mean and variance on the global
omitted-moment good event. No denominator clamp, sqrt or cancellation tolerance.
Used for independent candidate recheck; no optimization is needed.
"""
from bisect import bisect_left,bisect_right
from fractions import Fraction as R
import math
import numpy as np
from .weighted import integers
from ..distributions import WeightedDraw


class ClosedBounds:
    def __init__(self,draw):
        if not isinstance(draw,WeightedDraw):raise ValueError('iid finite weighted draw required')
        if np.any(draw.w<=0):raise ValueError('strict positive represented weights required')
        self.x=draw.x;X,xs=integers(draw.x);w,_=integers(draw.w);self.xs=xs;self.S=sum(w);z=[v-X[0] for v in X]
        self.P=[0];self.H=[0]
        for a,b in zip(w,z):self.P.append(self.P[-1]+a);self.H.append(self.H[-1]+a*b)
        M=self.H[-1];M2=sum(a*b*b for a,b in zip(w,z));mu=R(M,self.S*xs);second=R(M2,self.S*xs*xs)
        if second<=mu*mu:raise ValueError('nondegenerate global law required')
        if draw.metadata.get('model')=='DP':
            vals=[draw.metadata[k] for k in ['residual_mass','first_moment_bound','second_moment_bound','moment_risk']]
            if not np.isfinite(vals).all() or not 0<=vals[0]<1 or min(vals[1:])<0:raise ValueError('valid omitted moment controls required')
            r,m1,m2,risk=map(lambda v:R(float(v)),vals)
        else:r=m1=m2=risk=R(0)
        anchor=R(X[0],xs);e1=m1+r*abs(anchor);e2=m2+2*abs(anchor)*m1+r*anchor*anchor
        self.keep=1-r;self.r=r;self.risk=risk
        self.ml=self.keep*mu-e1;self.mh=self.keep*mu+e1;self.e1=e1
        minmu=R(0) if self.ml<=0<=self.mh else min(self.ml*self.ml,self.mh*self.mh)
        self.vl=max(R(0),self.keep*second-max(self.ml*self.ml,self.mh*self.mh))
        self.vh=max(R(0),self.keep*second+e2-minmu)

    def event(self,L,U,c=.9,eta=.1):
        if L>U or not np.isfinite([L,U,c,eta]).all() or not 0<c<1 or eta<0:raise ValueError('valid closed query required')
        i,j=bisect_left(self.x,L),bisect_right(self.x,U);mass=R(self.P[j]-self.P[i],self.S);raw=R(self.H[j]-self.H[i],self.S*self.xs)
        pl=self.keep*mass;pu=pl+self.r;cc=R(float(c));ee=R(float(eta))**2
        if pu<cc:return False,False
        if pl<=0:return False,True # cannot bound conditional retained mean
        quot=[(self.keep*raw+s*self.e1)/den for s in [-1,1] for den in [pl,pu]]
        dl=min(quot)-self.mh;dh=max(quot)-self.ml
        min_delta=R(0) if dl<=0<=dh else min(dl*dl,dh*dh)
        maximum=max(dl*dl,dh*dh)
        lower=pl>=cc and maximum<=ee*self.vl and self.vl>0
        upper=min_delta<=ee*self.vh and self.vh>0
        return bool(lower),bool(upper)


def bank(draws,intervals,c=.9,eta=.1):
    lo=[];hi=[];risk=0.
    for d in draws:
        b=ClosedBounds(d);pairs=[b.event(float(L),float(U),c,eta) for L,U in intervals];lo.append([p[0] for p in pairs]);hi.append([p[1] for p in pairs]);risk+=float(b.risk)
    return dict(lower=np.array(lo,bool),upper=np.array(hi,bool),risk=risk)
