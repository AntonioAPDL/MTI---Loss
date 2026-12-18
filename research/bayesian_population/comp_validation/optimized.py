"""Cached, density-bounded Python reference for opt-in mixture paths."""
import heapq,math
from fractions import Fraction
import numpy as np
from ..distributions import MixtureDraw
from ..functional import allowance_value


def shape(draw):
    if not isinstance(draw,MixtureDraw):return 'unknown'
    if len(draw.weights)==1:return 'single_kernel_strict_unimodal'
    common_variance=bool(np.all(draw.variance==draw.variance[0]))
    if common_variance and (Fraction(float(draw.loc.max()))-Fraction(float(draw.loc.min())))**2<4*Fraction(float(draw.variance[0])):return 'strict_log_concave_normal_coordinate'
    if draw.domain=='real' and np.all(draw.loc==draw.loc[0]):return 'common_center_real_strict_unimodal'
    return 'unknown'


def density_bounds(draw,a,b):
    modes=draw.offset+draw.scale*(draw.loc if draw.domain=='real' else np.exp(draw.loc-draw.variance))
    def components(x):
        z=draw._coordinate(x)
        log=-.5*((z-draw.loc)/draw.sd)**2-np.log(draw.sd)-.5*np.log(2*np.pi)-np.log(draw.scale)
        if draw.domain=='positive':
            with np.errstate(invalid='ignore'):log=log-z
        with np.errstate(over='ignore',invalid='ignore',under='ignore'):v=np.exp(log)
        return np.where(np.isfinite(z),v,0.)
    va,vb=components(a),components(b);vc=components(np.clip(modes,a,b))
    # Numerical guard, not rigorous directed rounding.
    low=float(draw.weights@np.minimum(va,vb));high=float(draw.weights@np.maximum(np.maximum(va,vb),vc))
    return max(0,low*(1-1e-12)),high*(1+1e-12)


class CachedSolver:
    def __init__(self,draw,c=.9,gap=1e-6,cap=65536):
        if not isinstance(draw,MixtureDraw) or not 0<c<1 or not np.isfinite(gap) or gap<=0 or not isinstance(cap,(int,np.integer)) or cap<3:raise ValueError('invalid continuous problem')
        draw=MixtureDraw(draw.weights.copy(),draw.loc.copy(),draw.variance.copy(),draw.domain,draw.offset,draw.scale,draw.metadata)
        self.draw=draw;self.c=c;self.tol=gap*draw.sigma;self.cap=cap;self.cache={};self.hits=0;self.pruned=0;self.u_mode=None;self.root_error=0.;self.budget_start=len(self.cache)

    def node(self,u):
        u=float(u)
        if u in self.cache:self.hits+=1;return self.cache[u]
        if len(self.cache)-self.budget_start>=self.cap:raise ArithmeticError('evaluation budget exhausted')
        L,U=self.draw.quantile(np.array([u,min(1,u+self.c)]));v=(float(L),float(U),float(U-L))
        self.cache[u]=v;return v

    def disp(self,u):
        l,r,_=self.node(u);return float(self.draw.interval_raw(l,r,1)/self.c-self.draw.mu)

    def root(self,target):
        a,b=0.,1-self.c;da,db=self.disp(a),self.disp(b)
        if target<=da:return a
        if target>=db:return b
        u=(a+b)/2
        for _ in range(100):
            delta=self.disp(u)-target
            if abs(delta)<=2e-13*self.draw.sigma:
                left,right=max(a,u-1e-13),min(b,u+1e-13)
                if left<right and self.disp(left)<=target and self.disp(right)>=target:
                    A,B=self.node(left),self.node(right);variation=B[1]-A[1]+B[0]-A[0]+1e-12*self.draw.sigma
                    if variation<=self.tol*.05:
                        self.root_error=max(self.root_error,variation);return u
            if delta<0:a=u
            else:b=u
            width=self.node(u)[2];p=u-self.c*delta/width
            u=p if a<p<b and math.isfinite(p) else (a+b)/2
        raise ArithmeticError('shift root unresolved')

    def bound(self,a,b):
        la,ua,wa=self.node(a);lb,ub,wb=self.node(b);basic=max(0,ua-lb)
        fl0,fl1=density_bounds(self.draw,la,lb);fu0,fu1=density_bounds(self.draw,ua,ub)
        if fl0>fu1:self.pruned+=1;return wa
        if fl1<fu0:self.pruned+=1;return wb
        if fl0>0 and fu0>0:
            low=1/fu1-1/fl0;high=1/fu0-1/fl1
            basic=max(basic,wa+min(0,low*(b-a)),wb-max(0,high*(b-a)))
        return basic

    def solve(self,eta):
        self.root_error=0.;self.budget_start=len(self.cache)
        allow=allowance_value(self.draw,eta,None,self.c);end=1-self.c
        if math.isinf(allow):a,b=0.,end
        else:a,b=self.root(-allow),self.root(allow)
        if a==b:best=self.node(a)[2];start=a;gap=0.
        elif shape(self.draw)!='unknown':
            if self.u_mode is None:
                lo,hi=0.,end
                for _ in range(60):
                    u=(lo+hi)/2;l,r,_=self.node(u)
                    if float(self.draw.density(l))<float(self.draw.density(r)):lo=u
                    else:hi=u
                self.u_mode=(lo+hi)/2
            start=min(b,max(a,self.u_mode));best=self.node(start)[2];gap=self.tol/10
        else:
            us=np.linspace(a,b,17);vals=[self.node(u)[2] for u in us];i=int(np.argmin(vals));best=vals[i];start=float(us[i])
            heap=[(self.bound(float(l),float(r)),float(l),float(r)) for l,r in zip(us,us[1:])];heapq.heapify(heap)
            attempts=0
            while heap and best-heap[0][0]>.8*self.tol and attempts<self.cap:
                lower,l,r=heapq.heappop(heap)
                if lower>=best-.8*self.tol:continue
                mid=(l+r)/2;value=self.node(mid)[2]
                if value<best:best=value;start=mid
                for aa,bb in [(l,mid),(mid,r)]:heapq.heappush(heap,(self.bound(aa,bb),aa,bb))
                attempts+=1
            gap=max(0,best-heap[0][0]) if heap else self.tol
        gap+=self.root_error
        L,U,width=self.node(start);d=self.disp(start);closed=self.draw.closed_interval_stats(L,U)
        if not math.isfinite(width) or abs(d)>allow+1e-8*self.draw.sigma or abs(float(closed['mass'])-self.c)>1e-10 or abs(float(closed['displacement']))>allow+1e-8*self.draw.sigma:raise ArithmeticError('candidate infeasible')
        return dict(eta=float(eta),L=L,U=U,width=width,start=start,displacement=d,mass=self.c,mean=self.draw.mu+d,
                    closed_mass=float(closed['mass']),closed_displacement=float(closed['displacement']),
                    numerical_gap=float(gap),status='numerical_gap_met' if gap<=self.tol else 'unresolved_global_gap',
                    evaluations=len(self.cache),cache_hits=self.hits,monotone_prunes=self.pruned,shape=shape(self.draw),
                    tie='near ties not excluded' if shape(self.draw)=='unknown' else False)

    def path(self,etas):
        free=self.solve(np.inf);out=[]
        for eta in etas:
            r=self.solve(eta);price=r['width']-free['width'];error=r['numerical_gap']+free['numerical_gap']
            if price< -error-1e-10*self.draw.sigma:raise ArithmeticError('price below numerical bound')
            r.update(price=max(0,price),raw_price=price,price_error_bound=error,free_width=free['width'],free_status=free['status']);out.append(r)
        return out
