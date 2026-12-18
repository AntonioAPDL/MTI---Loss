"""Exact finite-input fractional sweep, including separate breakpoint supports.

All binary64 inputs are interpreted as exact rationals and masses normalized
exactly. Standardized feasibility is compared after squaring, with no sqrt
roundoff and no mass epsilon. This is opt-in; frozen BB semantics are retained.
"""
from bisect import bisect_left,bisect_right
from fractions import Fraction as R
import math
import numpy as np
from ..distributions import WeightedDraw


def rational(value):return R(float(value))


class ExactSweep:
    def __init__(self,draw,c=.9):
        if (not isinstance(draw,WeightedDraw) or not 0<c<1 or not np.isfinite(draw.x).all() or not np.isfinite(draw.w).all() or np.any(draw.w<=0) or np.any(np.diff(draw.x)<=0) or not np.isfinite(draw.sigma) or draw.sigma<=0):raise ValueError('valid nondegenerate weighted law and content required')
        self.draw=draw;self.c=rational(c);self.x=[rational(x) for x in draw.x]
        ww=[rational(v) for v in draw.w];total=sum(ww);self.w=[v/total for v in ww]
        self.P=[R(0)];self.H=[R(0)];anchor=self.x[0];self.z=[x-anchor for x in self.x]
        for w,z in zip(self.w,self.z):self.P.append(self.P[-1]+w);self.H.append(self.H[-1]+w*z)
        self.mu=self.H[-1];self.var=sum(w*(z-self.mu)**2 for w,z in zip(self.w,self.z))
        if self.var<=0:raise ValueError('positive variance required')
        self.end=1-self.c
        breaks=sorted({R(0),self.end}|{v for p in self.P for v in [p,p-self.c] if 0<=v<=self.end})
        self.candidates=[]
        for u in breaks:
            i,j=self.support(u);d=self.displacement(u)
            self.candidates.append((self.x[j]-self.x[i],i,j,u,u,d,d,False))
        for a,b in zip(breaks,breaks[1:]):
            if a==b:continue
            i,j=self.support((a+b)/2);da,db=self.displacement(a),self.displacement(b)
            self.candidates.append((self.x[j]-self.x[i],i,j,a,b,da,db,True))
        self.candidates.sort(key=lambda v:(v[0],v[1],v[2],v[3],v[7]))

    def integral(self,u):
        if u==1:return self.H[-1]
        i=min(bisect_right(self.P,u)-1,len(self.w)-1)
        return self.H[i]+(u-self.P[i])*self.z[i]

    def displacement(self,u):return (self.integral(u+self.c)-self.integral(u))/self.c-self.mu

    def support(self,u):
        # Lower boundary mass zero is excluded by right search; upper zero mass
        # is excluded by left search. Thus breakpoints have their own tight hull.
        return min(bisect_right(self.P,u)-1,len(self.w)-1),min(bisect_left(self.P,u+self.c)-1,len(self.w)-1)

    def path(self,etas,absolute=False):
        out=[];sd=math.sqrt(float(self.var));c=float(self.c)
        for eta in etas:
            if math.isnan(eta) or eta<0:raise ValueError('nonnegative allowance required')
            bound=None if math.isinf(eta) else rational(eta)**2*(1 if absolute else self.var)
            def feasible(d):return bound is None or d*d<=bound
            selected=[];best=None
            for row in self.candidates:
                width,i,j,a,b,da,db,opened=row
                if best is not None and width>best:break
                if not opened:ok=feasible(da)
                elif da==db:ok=feasible(da)
                elif da<0<db:ok=True
                elif da>=0:ok=bound is None or da*da<bound
                else:ok=bound is None or db*db<bound
                if not ok:continue
                best=width;selected.append(row)
            if not selected:raise ArithmeticError('no exact feasible weighted slice')
            row=selected[0];width,i,j,a,b,da,db,opened=row
            if not opened:u=a
            elif da<0<db:u=a+(-da)*(b-a)/(db-da)
            elif da==db:u=(a+b)/2
            else:
                u=(a+b)/2;edge=a if da>=0 else b
                for _ in range(4096):
                    if feasible(self.displacement(u)):break
                    u=(u+edge)/2
                else:raise ArithmeticError('exact representative could not be resolved within bit cap')
            disp=self.displacement(u);assert feasible(disp)
            assigned=[max(R(0),min(self.P[k+1],u+self.c)-max(self.P[k],u)) for k in range(len(self.w))]
            positive=[k for k,v in enumerate(assigned) if v>0]
            assert positive[0]==i and positive[-1]==j
            exact_closed=sum(self.w[i:j+1]);closed_d=sum(w*z for w,z in zip(self.w[i:j+1],self.z[i:j+1]))/exact_closed-self.mu
            supports=sorted({(r[1],r[2]) for r in selected})
            out.append(dict(eta=None if absolute else float(eta),epsilon=float(eta) if absolute else None,allowance_value=float(eta),L=float(self.x[i]),U=float(self.x[j]),width=float(width),
                start=float(u),start_rational=str(u),mass=c,mean=float(self.x[0]+self.mu+disp),displacement=float(disp),
                standardized_displacement=float(disp)/sd,closed_mass=float(exact_closed),closed_displacement=float(closed_d),
                status='exact_rational_finite_law',allowance_type='absolute' if absolute else 'standardized',numerical_gap=0.,support_ids=[i,j],tie=len(supports)>1,
                tied_support_ids=[list(s) for s in supports],optimal_cell_constraints=[dict(start=[str(r[3]),str(r[4])],unrestricted_displacement=[str(r[5]),str(r[6])],open=r[7],allowed_squared=None if bound is None else str(bound),intersection_required=True) for r in selected],
                evaluations=len(self.candidates),posterior_draw=self.draw.metadata,
                note='exact given finite input masses; DP truncation remains a separate approximation'))
        free=next((r for r in out if math.isinf(r['allowance_value'])),None)
        if free:
            for r in out:r.update(price=r['width']-free['width'],raw_price=r['width']-free['width'],price_error_bound=0.,free_width=free['width'])
        return out


def pair_oracle(draw,c,eta):
    """Independent exhaustive support-pair capacity/moment test (small n only)."""
    x=[rational(z) for z in draw.x];p=[rational(w) for w in draw.w];s=sum(p);p=[w/s for w in p]
    cc=rational(c);mu=sum(w*z for w,z in zip(p,x));var=sum(w*(z-mu)**2 for w,z in zip(p,x))
    bound=None if math.isinf(eta) else rational(eta)**2*var;best=None;supports=[]
    for i in range(len(x)):
        for j in range(i,len(x)):
            if i==j:
                if p[i]<cc:continue
                low=high=x[i]-mu
            else:
                inside=sum(p[i+1:j]);need=cc-inside
                if need<=0 or need>p[i]+p[j]:continue
                lower=max(R(0),need-p[j]);upper=min(p[i],need)
                # tight support requires both boundary allocations >0
                if lower>=need or upper<=0:continue
                a=sum(w*z for w,z in zip(p[i+1:j],x[i+1:j]))
                low=(a+upper*x[i]+(need-upper)*x[j])/cc-mu
                high=(a+lower*x[i]+(need-lower)*x[j])/cc-mu
                # Extremal endpoint allocations may be excluded. Exact zero
                # target at a boundary is legal only if both masses positive.
                if bound==0:
                    allocation=(cc*mu-a-need*x[j])/(x[i]-x[j])
                    if not (0<allocation<need and lower<=allocation<=upper):continue
            minimum=R(0) if low<=0<=high else min(abs(low),abs(high))
            if bound is not None and minimum*minimum>bound:continue
            width=x[j]-x[i]
            if best is None or width<best:best=width;supports=[(i,j)]
            elif width==best:supports.append((i,j))
    return None if best is None else float(best)
