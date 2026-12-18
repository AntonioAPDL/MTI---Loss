"""Fractional discrete and globally bracketed continuous MTI functionals."""
import heapq
import numpy as np
from scipy.optimize import brentq
from .distributions import WeightedDraw
from .native import profile


def allowance_value(draw,eta,epsilon,c):
    if not np.isfinite(c) or not 0<c<1:raise ValueError('content must lie in (0,1)')
    if epsilon is not None:
        if eta is not None:raise ValueError('choose eta or epsilon, not both')
        value=float(epsilon)
    else:
        if eta is None or draw.sigma<=0:raise ValueError('positive SD and eta required')
        value=float(eta)*draw.sigma
    if np.isnan(value) or value<0:raise ValueError('nonnegative finite/infinite allowance required')
    return value


def window(draw,u,c):
    u=np.asarray(u,float)
    joined=np.concatenate([u.ravel(),np.minimum(1,u+c).ravel()])
    values=draw.quantile(joined).reshape(2,*u.shape)
    L,U=values[0],values[1]
    if isinstance(draw,WeightedDraw):
        mean=(draw.integrated_quantile(u+c)-draw.integrated_quantile(u))/c
    else:
        mean=draw.interval_raw(L,U,1)/c
    return L,U,mean


def fixed_shift(draw,delta,c=.9):
    """Exact-content fractional/continuous slice at an absolute signed shift."""
    if not 0<c<1 or not np.isfinite(delta):raise ValueError('invalid fixed shift')
    target=draw.mu+float(delta)
    def f(u):return float(window(draw,u,c)[2])-target
    low,high=f(0),f(1-c)
    tol=1e-11*max(draw.sigma,abs(target),1e-12)
    if low>tol or high< -tol:raise ValueError('unattainable signed shift')
    if isinstance(draw,WeightedDraw):
        breaks=np.unique(np.clip(np.r_[draw.p,draw.p-c],0,1-c))
        values=(draw.integrated_quantile(breaks+c)-draw.integrated_quantile(breaks))/c
        u=float(np.interp(target,values,breaks))
    else:
        u=0. if abs(low)<=tol else 1-c if abs(high)<=tol else brentq(f,0,1-c,xtol=1e-14)
    L,U,mean=window(draw,u,c)
    if isinstance(draw,WeightedDraw):
        a=np.maximum(0,np.minimum(draw.p[1:],u+c)-np.maximum(draw.p[:-1],u))
        keep=a>1e-13
        if not keep.any():raise ArithmeticError('empty fractional window')
        L,U=draw.x[keep][[0,-1]];mean=a@draw.x/c
    return dict(L=float(L),U=float(U),start=u,mass=c,mean=float(mean),
                displacement=float(mean-draw.mu),width=float(U-L),status='fixed_shift')


def optimum(draw,c=.9,eta=.1,epsilon=None,relative_gap=1e-6,
            feasibility=1e-8,max_evaluations=65536,grid=65):
    """Return numerical gap and status, never assume a unimodal width curve.

    Continuous lower bounds use monotonic quantiles: w(u)>=Q(a+c)-Q(b).
    Quantiles are finite-precision inversions, so this is a numerical objective
    gap, not an interval-arithmetic certificate. Cap breaches remain unresolved.
    """
    allow=allowance_value(draw,eta,epsilon,c)
    if relative_gap<=0 or grid<3 or max_evaluations<grid:raise ValueError('invalid solver budget')
    if isinstance(draw,WeightedDraw):
        z=profile(draw,c,allow)
        s=fixed_shift(draw,z[3]*draw.sigma,c)
        # Native selected supports are authoritative, including tight breakpoints.
        s.update(L=float(z[0]),U=float(z[1]),width=float(z[2]),
                 status='fractional_kernel',numerical_gap=0.,evaluations=len(draw.x)*2,
                 feasible_signed_tilt_range=[float(z[11]*draw.sigma),float(z[12]*draw.sigma)],
                 tie='support/allocation ambiguity possible',
                 active=bool(abs(abs(s['displacement'])-allow)<=feasibility*draw.sigma))
    else:
        def displacement(u):return float(window(draw,u,c)[2])-draw.mu
        dlo,dhi=displacement(0),displacement(1-c)
        if allow==0:
            s=fixed_shift(draw,0,c)
            s.update(numerical_gap=0.,evaluations=0,tie=False,active=True)
        else:
            a=0. if dlo>=-allow else brentq(lambda u:displacement(u)+allow,0,1-c,xtol=1e-14)
            b=1-c if dhi<=allow else brentq(lambda u:displacement(u)-allow,0,1-c,xtol=1e-14)
            if a>b:raise ArithmeticError('empty feasible continuous start set')
            u=np.linspace(a,b,grid);L,U,_=window(draw,u,c);ww=U-L
            index=int(np.argmin(ww)); best=float(ww[index]); start=float(u[index])
            if not np.isfinite(best):raise ArithmeticError('no finite feasible incumbent')
            tol=relative_gap*draw.sigma
            bounds=np.maximum(0,draw.quantile(u[:-1]+c)-draw.quantile(u[1:]))
            heap=[(float(lb),float(l),float(r)) for lb,l,r in zip(bounds,u[:-1],u[1:])]
            heapq.heapify(heap); count=grid
            while heap and best-heap[0][0]>tol and count<max_evaluations:
                batch=[heapq.heappop(heap) for _ in range(min(256,len(heap),max_evaluations-count))]
                batch=[v for v in batch if v[0]<best-tol]
                if not batch:continue
                left=np.array([v[1] for v in batch]);right=np.array([v[2] for v in batch]);mid=(left+right)/2
                lval,uval,_=window(draw,mid,c); widths=uval-lval
                k=int(np.argmin(widths))
                if widths[k]<best:best=float(widths[k]);start=float(mid[k])
                aa=np.r_[left,mid];bb=np.r_[mid,right]
                lows=np.maximum(0,draw.quantile(aa+c)-draw.quantile(bb))
                for lb,l,r in zip(lows,aa,bb):
                    if lb<best-tol:heapq.heappush(heap,(float(lb),float(l),float(r)))
                count+=len(mid)
            gap=max(0,best-heap[0][0]) if heap else min(tol,best)
            L,U,mean=window(draw,start,c)
            disp=float(mean-draw.mu)
            if abs(disp)>allow+feasibility*draw.sigma:raise ArithmeticError('continuous feasibility residual')
            s=dict(L=float(L),U=float(U),start=start,mass=c,mean=float(mean),
                   displacement=disp,width=float(U-L),numerical_gap=float(gap),evaluations=count,
                   status='numerical_gap_met' if gap<=tol else 'unresolved_global_gap',
                   tie='near-ties not excluded',active=bool(abs(abs(disp)-allow)<=feasibility*draw.sigma))
        s.setdefault('feasible_signed_tilt_range',[s['displacement'],s['displacement']])
    closed=draw.closed_interval_stats(s['L'],s['U'])
    s.update(closed_mass=float(closed['mass']),closed_displacement=float(closed['displacement']),
             allowance=allow,units='measurement',posterior_draw=draw.metadata)
    return s


def path(draws,etas=(0,.05,.10,.20,.25,1),c=.9,**controls):
    """Common draws across eta and explicit infinity; prices paired per draw."""
    output=[]
    for draw in draws:
        free=optimum(draw,c,eta=np.inf,**controls)
        for eta in etas:
            s=optimum(draw,c,eta=float(eta),**controls)
            price=s['width']-free['width']; bound=s['numerical_gap']+free['numerical_gap']
            if price < -bound-1e-10*draw.sigma:raise ArithmeticError('negative price beyond solver error')
            s.update(eta=float(eta),price=max(0.,price),raw_price=price,
                     price_error_bound=bound,free_width=free['width'],free_status=free['status'])
            output.append(s)
    return output
