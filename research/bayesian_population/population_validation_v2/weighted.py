"""Exact integer mass sweep. Binary64 inputs, arbitrary precision, no filter.

Coordinate s=u*S*den(c); x=X/scale; D(s)=S*A(s)-h*M.
Thus standardized feasibility is D² den(eta)² <= num(eta)² h² V,
V=S*M2-M². All candidate tests and width/tie ordering use integers.
Only a selected representative and serialized proof metadata use Fraction.
"""
from bisect import bisect_left,bisect_right
from fractions import Fraction as R
from heapq import merge
import math
import numpy as np
from ..distributions import WeightedDraw


def integers(values):
    ratios=[float(v).as_integer_ratio() for v in values]
    scale=max(b for a,b in ratios)
    return [a*(scale//b) for a,b in ratios],scale


class IntegerSweep:
    def __init__(self,draw,c=.9):
        if (not isinstance(draw,WeightedDraw) or not 0<c<1 or not np.isfinite(draw.x).all() or not np.isfinite(draw.w).all() or np.any(draw.w<=0) or np.any(np.diff(draw.x)<=0) or not np.isfinite(draw.sigma) or draw.sigma<=0):raise ValueError('nondegenerate ordered finite law required')
        self.draw=draw;self.c=R(float(c));cn,cd=self.c.numerator,self.c.denominator
        self.X,self.xscale=integers(draw.x);self.z=[x-self.X[0] for x in self.X]
        self.w,self.wscale=integers(draw.w);self.S=sum(self.w);self.T=self.S*cd;self.h=cn*self.S;self.end=self.T-self.h
        self.P=[0];self.H=[0]
        for w,z in zip(self.w,self.z):self.P.append(self.P[-1]+w*cd);self.H.append(self.H[-1]+w*cd*z)
        self.M=sum(w*z for w,z in zip(self.w,self.z));M2=sum(w*z*z for w,z in zip(self.w,self.z));self.V=self.S*M2-self.M*self.M
        if self.V<=0:raise ValueError('positive variance required')
        self.den=self.h*self.S*self.xscale
        breaks=[]
        for v in merge((p for p in self.P if 0<=p<=self.end),(p-self.h for p in self.P if 0<=p-self.h<=self.end)):
            if not breaks or breaks[-1]!=v:breaks.append(v)
        self.candidates=[]
        for u in breaks:
            i,j=self.support(u);d=self.dnum(u)
            self.candidates.append((self.X[j]-self.X[i],i,j,u,u,d,d,False))
        for a,b in zip(breaks,breaks[1:]):
            # The open cell cannot contain a breakpoint, so right of a and left
            # of b+h identify its support with no midpoint ambiguity.
            i=min(bisect_right(self.P,a)-1,len(self.w)-1)
            j=min(bisect_left(self.P,b+self.h)-1,len(self.w)-1)
            self.candidates.append((self.X[j]-self.X[i],i,j,a,b,self.dnum(a),self.dnum(b),True))
        self.candidates.sort(key=lambda r:(r[0],r[1],r[2],r[3],r[7]))
        self.bitlength=max(abs(v).bit_length() for v in [self.den,self.V,self.T,*self.X,*self.w])

    def integral(self,s):
        if s==self.T:return self.H[-1]
        i=min(bisect_right(self.P,s)-1,len(self.w)-1)
        return self.H[i]+(s-self.P[i])*self.z[i]

    def dnum(self,s):return self.S*(self.integral(s+self.h)-self.integral(s))-self.h*self.M
    def support(self,s):return min(bisect_right(self.P,s)-1,len(self.w)-1),min(bisect_left(self.P,s+self.h)-1,len(self.w)-1)

    def path(self,etas,absolute=False):
        etas=list(etas)
        if not etas:raise ValueError('nonempty allowance grid required')
        out=[];sd=math.sqrt(float(R(self.V,self.S*self.S*self.xscale*self.xscale)))
        for eta in etas:
            eta=float(eta)
            if math.isnan(eta) or eta<0:raise ValueError('nonnegative allowance required')
            if math.isinf(eta):bound=None;ed=1
            else:
                en,ed=eta.as_integer_ratio();bound=en*en*(self.den*self.den if absolute else self.h*self.h*self.V)
            def feasible(d):return bound is None or d*d*ed*ed<=bound
            selected=[];best=None
            for row in self.candidates:
                width,i,j,a,b,da,db,opened=row
                if best is not None and width>best:break
                if not opened or da==db:ok=feasible(da)
                elif da<0<db:ok=True
                elif da>=0:ok=bound is None or da*da*ed*ed<bound
                else:ok=bound is None or db*db*ed*ed<bound
                if ok:best=width;selected.append(row)
            if not selected:raise ArithmeticError('no feasible exact slice')
            width,i,j,a,b,da,db,opened=selected[0]
            if not opened:s=R(a)
            elif da<0<db:s=R(a)+R(-da*(b-a),db-da)
            elif da==db:s=R(a+b,2)
            else:
                s=R(a+b,2);edge=a if da>=0 else b
                for _ in range(4096):
                    if feasible(self.dnum(s)):break
                    s=(s+edge)/2
                else:raise ArithmeticError('representative bit cap exceeded')
            d=self.dnum(s);assert feasible(d) and self.support(s)==(i,j)
            disp=d/self.den;mass=sum(self.w[i:j+1]);closed=R(sum(w*z for w,z in zip(self.w[i:j+1],self.z[i:j+1])),mass*self.xscale)-R(self.M,self.S*self.xscale)
            supports=sorted({(r[1],r[2]) for r in selected})
            squared=None if bound is None else str(R(bound,ed*ed*self.den*self.den))
            out.append(dict(eta=None if absolute else eta,epsilon=eta if absolute else None,allowance_value=eta,L=float(self.draw.x[i]),U=float(self.draw.x[j]),width=float(R(width,self.xscale)),start=float(s/self.T),start_rational=str(s/self.T),mass=float(self.c),mean=float(R(self.X[0],self.xscale)+R(self.M,self.S*self.xscale)+disp),displacement=float(disp),standardized_displacement=float(disp)/sd,closed_mass=float(R(mass,self.S)),closed_displacement=float(closed),status='exact_integer_finite_law',allowance_type='absolute' if absolute else 'standardized',numerical_gap=0.,support_ids=[i,j],tie=len(supports)>1,tied_support_ids=[list(s) for s in supports],optimal_cell_constraints=[dict(start=[str(R(r[3],self.T)),str(R(r[4],self.T))],unrestricted_displacement=[str(R(r[5],self.den)),str(R(r[6],self.den))],open=r[7],allowed_squared=squared,intersection_required=True) for r in selected],evaluations=len(self.candidates),integer_bitlength=self.bitlength,posterior_draw=self.draw.metadata,note='exact finite binary64 law; not an infinite-DP certificate'))
        free=next((r for r in out if math.isinf(r['allowance_value'])),None)
        if free:
            for r in out:r.update(price=r['width']-free['width'],raw_price=r['width']-free['width'],free_width=free['width'],price_error_bound=0.)
        return out

    def fixed_shift(self,delta):
        """Absolute signed target; exact shift via translated displacement rows."""
        delta=float(delta)
        if not math.isfinite(delta):raise ValueError('finite signed shift required')
        target=R(delta)*self.den;shifted=[]
        for w,i,j,a,b,da,db,o in self.candidates:shifted.append((w,i,j,a,b,da-target,db-target,o))
        old=self.candidates
        try:
            # Path reconstruction depends on dnum too; use an exact zero-band
            # search directly, retaining original moment convention.
            selected=[];best=None
            for row in shifted:
                w,i,j,a,b,da,db,o=row
                if best is not None and w>best:break
                ok=da==0 if not o or da==db else da<0<db
                if ok:best=w;selected.append(row)
            if selected:
                w,i,j,a,b,da,db,o=selected[0]
                s=R(a) if not o else R(a+b,2) if da==db else R(a)+(-da)*(b-a)/(db-da)
                assert self.dnum(s)==target and self.support(s)==(i,j)
                supports=sorted({(r[1],r[2]) for r in selected})
                return dict(L=float(self.draw.x[i]),U=float(self.draw.x[j]),width=float(R(w,self.xscale)),start_rational=str(s/self.T),displacement=delta,support_ids=[i,j],tied_support_ids=[list(v) for v in supports],tie=len(supports)>1,optimal_cell_constraints=[dict(start=[str(R(r[3],self.T)),str(R(r[4],self.T))],open=r[7],target_displacement=str(R(delta))) for r in selected],status='exact_integer_fixed_shift')
        finally:self.candidates=old
        raise ArithmeticError('signed shift outside attainable range')
