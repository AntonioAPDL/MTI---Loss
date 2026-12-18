"""DP partition Rao-Blackwell diagnostic, never a certified approval backend.

The mathematical bounds are rigorous on the residual good event. Floating Beta
SF is independently checked numerically, not an interval-arithmetic certificate.
"""
import math
import numpy as np
from scipy.stats import beta
from .dp import Base,group_draw,content
from ..engines import generator


def conditional(a,b,mi,mo,vi,vo,c=.9,eta=.1,absolute=False):
    if not np.isfinite([a,b,mi,mo,vi,vo,c]).all() or min(a,b)<=0 or min(vi,vo)<0 or not 0<c<1 or math.isnan(eta) or eta<0:raise ValueError('valid group moments and Beta shapes required')
    D=mi-mo
    if not absolute and D==0 and vi==0 and vo==0:raise ArithmeticError('degenerate standardized population')
    if math.isinf(eta):lo=hi=c
    elif absolute:
        lo=hi=max(c,0.,1-eta/abs(D)) if D else c
    elif eta==0:
        lo=hi=c if D==0 else 1.
    else:
        def G(p):return ((1-p)*D)**2-eta*eta*(p*vi+(1-p)*vo+p*(1-p)*D*D)
        if G(c)<=0:lo=hi=c
        else:
            lo,hi=c,1.
            for _ in range(64):
                mid=(lo+hi)/2
                if mid==lo or mid==hi:break
                if G(mid)>0:lo=mid
                else:hi=mid
    return dict(lower=float(beta.sf(hi,a,b)),upper=float(beta.sf(lo,a,b)),threshold=[lo,hi])


def moment_intervals(d):
    r=d.metadata.get('residual_mass',0.);m1=d.metadata.get('first_moment_bound',0.);m2=d.metadata.get('second_moment_bound',0.)
    # Center at a stored support point, carrying transformed residual moments.
    anchor=float(d.x[0]);w=d.w.astype(np.longdouble);w=w/w.sum();z=d.x.astype(np.longdouble)-anchor
    mu=float(w@z);e2=float(w@(z*z));e1z=m1+r*abs(anchor);e2z=m2+2*abs(anchor)*m1+r*anchor*anchor
    pad=128*np.finfo(float).eps*(1+abs(mu)+e2+anchor*anchor)
    ml,mh=(1-r)*mu-e1z-pad,(1-r)*mu+e1z+pad
    ql,qh=(1-r)*e2-pad,(1-r)*e2+e2z+pad
    minmu=0 if ml<=0<=mh else min(ml*ml,mh*mh)
    return dict(mean=[anchor+ml,anchor+mh],variance=[max(0,ql-max(ml*ml,mh*mh)),max(0,qh-minmu)],risk=d.metadata.get('moment_risk',0.))


def bounded_h(a,b,inside,outside,c=.9,eta=.1):
    i,o=moment_intervals(inside),moment_intervals(outside)
    dl=i['mean'][0]-o['mean'][1];dh=i['mean'][1]-o['mean'][0]
    Dlo=0. if dl<=0<=dh else min(abs(dl),abs(dh));Dhi=max(abs(dl),abs(dh))
    # For p>=1/(1+eta²), the covariance bound guarantees feasibility.
    # Below that threshold coefficient of D² in G is positive: high D/low v
    # sufficient, low D/high v necessary. Each event is nested up to p=1.
    low=conditional(a,b,Dhi,0.,i['variance'][0],o['variance'][0],c,eta)['lower'] if Dhi or i['variance'][0] or o['variance'][0] else 0.
    high=conditional(a,b,Dlo,0.,i['variance'][1],o['variance'][1],c,eta)['upper'] if Dlo or i['variance'][1] or o['variance'][1] else 1.
    if low>high+1e-12:raise ArithmeticError('non-nested group enclosure')
    return low,high,i['risk']+o['risk']


def rb(data,interval,draws=768,seed=1,base=None,alpha=1,c=.9,eta=.1):
    base=base or Base();x=np.asarray(data,float);L,U=map(float,interval)
    s=content(x,L,U,c,alpha,base);a,b=s['a'],s['b']
    if a==0:return dict(lower=0.,upper=0.,mcse=0.,draws=0,kind='analytic zero content',qualified_for_approval=False)
    if b==0:raise ArithmeticError('degenerate p=1 requires variance-law audit')
    if eta>=math.sqrt((1-c)/c):return dict(lower=s['probability'],upper=s['probability'],mcse=0.,draws=0,kind='analytic content by covariance bound',qualified_for_approval=False)
    h=s['base_mass'];hout=s['base_outside_mass'];mask=(x>=L)&(x<=U);lo=[];hi=[];risk=0.
    bi=base.restrict(L,U,True) if h>0 else None;bo=base.restrict(L,U,False) if hout>0 else None
    for j in range(draws):
        di=group_draw(x[mask],alpha*h,bi,seed,j*2)
        do=group_draw(x[~mask],alpha*hout,bo,seed,j*2+1)
        l,u,r=bounded_h(a,b,di,do,c,eta);lo.append(l);hi.append(u);risk+=r
    mid=(np.array(lo)+hi)/2
    return dict(lower=float(np.mean(lo)),upper=float(np.mean(hi)),mcse=float(np.std(mid,ddof=1)/math.sqrt(draws)),draws=draws,truncation_risk=risk,kind='conditional partition bounded means; floating numerical diagnostic',qualified_for_approval=False,values_lower=lo,values_upper=hi)
