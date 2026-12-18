"""Versioned proper-DP decomposition, restricted bases, independent draw streams."""
from dataclasses import dataclass
from functools import lru_cache
import math
import numpy as np
from scipy.special import ndtr
from scipy.stats import norm,lognorm,truncnorm,beta
from ..engines import generator
from ..distributions import WeightedDraw,sample_input,normal_mass


@dataclass(frozen=True)
class Base:
    domain: str='real'
    sd: float=2.
    anchor: float=1.
    offset: float=0.
    regions: tuple=((-math.inf,math.inf),)

    def __post_init__(self):
        if self.domain not in ('real','positive') or not np.isfinite([self.sd,self.anchor,self.offset]).all() or self.sd<=0 or self.anchor<=0 or (self.domain=='positive' and self.offset!=0):raise ValueError('invalid fixed base/units')
        if not self.regions or any(math.isnan(a) or math.isnan(b) or a>=b for a,b in self.regions):raise ValueError('nonempty ordered base regions required')
        if any(self.regions[k][1]>self.regions[k+1][0] for k in range(len(self.regions)-1)):raise ValueError('disjoint regions required')
        if not self.mass()>0:raise ArithmeticError('base probability underflow/zero; unresolved')

    def bounds(self,a,b):
        if self.domain=='positive':
            if b<=0:return math.inf,math.inf
            return (-math.inf if a<=0 else math.log(a/self.anchor))/self.sd,math.log(b/self.anchor)/self.sd
        return (a-self.offset)/(self.anchor*self.sd),(b-self.offset)/(self.anchor*self.sd)

    def region_mass(self,a,b):
        lo,hi=self.bounds(a,b)
        return 0. if lo==hi else float(normal_mass(lo,hi))

    @lru_cache(maxsize=256)
    def mass(self):return sum(self.region_mass(a,b) for a,b in self.regions)

    @lru_cache(maxsize=512)
    def raw(self,k):
        """Unnormalized restricted moments under original base, k=0,1,2,4."""
        total=0.
        for a,b in self.regions:
            lo,hi=self.bounds(a,b);p=self.region_mass(a,b)
            if not p:continue
            if self.domain=='positive':
                total+=self.anchor**k*math.exp(.5*k*k*self.sd*self.sd)*float(normal_mass(lo-k*self.sd,hi-k*self.sd))
            else:
                if k==0:total+=p
                else:total+=p*float(truncnorm.moment(k,lo,hi,loc=self.offset,scale=self.anchor*self.sd))
        if not math.isfinite(total):raise ArithmeticError('nonrepresentable base moment')
        return total

    def moment(self,k):return self.raw(k)/self.mass()

    @lru_cache(maxsize=256)
    def eabs(self):
        if self.domain=='positive':return self.moment(1)
        total=0.
        for a,b in self.regions:
            for lo,hi,sgn in [(a,min(b,0.),-1),(max(a,0.),b,1)]:
                if lo>=hi:continue
                z0,z1=self.bounds(lo,hi);p=float(normal_mass(z0,z1));s=self.anchor*self.sd
                total+=sgn*(self.offset*p+s*(norm.pdf(z0)-norm.pdf(z1)))
        return total/self.mass()

    def sample(self,g,size):
        masses=np.array([self.region_mass(a,b) for a,b in self.regions]);p=masses/masses.sum()
        group=g.choice(len(p),size=size,p=p);u=g.random(size);out=np.empty(size)
        for k,(a,b) in enumerate(self.regions):
            mask=group==k
            if not mask.any():continue
            lo,hi=self.bounds(a,b);z=truncnorm.ppf(u[mask],lo,hi)
            out[mask]=self.anchor*np.exp(self.sd*z) if self.domain=='positive' else self.offset+self.anchor*self.sd*z
        if not np.isfinite(out).all():raise ArithmeticError('unrepresentable base draw')
        return out

    def restrict(self,L,U,inside=True):
        intervals=[(L,U)] if inside else [(-math.inf,L),(U,math.inf)]
        regions=tuple((max(a,c),min(b,d)) for a,b in self.regions for c,d in intervals if max(a,c)<min(b,d))
        return Base(self.domain,self.sd,self.anchor,self.offset,regions)


def prior_spec(domain,variant='primary',config=None):
    from .resources import config as load
    c=config or load();spec=dict(c['priors']['primary']);spec.update(c['priors'][variant])
    return spec['alpha'],Base(domain,spec['log_sd' if domain=='positive' else 'real_sd'])


def group_draw(data,alpha,base,seed,index,*,error=1e-8,risk=1e-8,mass_limit=1e-12,cap=2048,model='DP',stable_sticks=None):
    """Data may be empty for a pure prior restriction. BB requires nonempty data.

    All atom/stick streams are independent of top mass and observed W; extra
    refinement retains their exact prefix. No random atom is inspected to stop.
    """
    x=np.asarray(data,float);n=len(x)
    if x.ndim!=1 or not np.isfinite(x).all() or not np.isfinite([alpha,error,risk,mass_limit]).all() or alpha<0 or error<=0 or not 0<risk<1 or not 0<mass_limit<1 or not isinstance(cap,int) or cap<1 or (alpha==0 and n==0):raise ValueError('proper group and controls required')
    gW=generator(seed,index,0);W=gW.exponential(size=n);W=W/W.sum() if n else W
    if alpha==0:return WeightedDraw(x,W,dict(model='BB',seed=int(seed),draw=index,approximation='none'))
    if base is None:raise ValueError('proper base required with positive alpha')
    if base.domain=='positive' and np.any(x<=0):raise ValueError('observations outside positive support')
    v0=float(generator(seed,index,1).beta(alpha,n)) if n else 1.
    if v0==0:raise ArithmeticError('positive base coefficient underflow; unresolved')
    e1,e2=base.eabs(),base.moment(2)
    # A single pre-generated cap maintains prefix coupling. Stopping inspects
    # only residual mass, not future sticks or atom values.
    stable_sticks=alpha<.5 if stable_sticks is None else stable_sticks
    if stable_sticks:
        u=generator(seed,index,2).random(cap)
        if np.any(u==0):raise ArithmeticError('unrepresentable log stick uniform endpoint')
        logtails=np.log(u)/alpha
        sticks=-np.expm1(logtails)
    else:sticks=generator(seed,index,2).beta(1,alpha,size=cap)
    atoms=base.sample(generator(seed,index,3),cap)
    r=v0;weights=[];j=0;logr=math.log(v0)
    while r>mass_limit or 2*r*e1/risk>error or 2*r*e2/risk>error:
        if j==cap:raise ArithmeticError('residual cap unresolved')
        v=float(sticks[j]);w=r*v
        if not 0<v<=1 or w<=0 or (v==1 and not stable_sticks):raise ArithmeticError('stick/weight underflow or rounded endpoint')
        weights.append(w)
        if stable_sticks:
            logr+=float(logtails[j])
            # Preserve a positive upper bound when the actual residual cannot
            # be represented. Its log records the smaller mass; never exact 0.
            r=float(np.nextafter(math.exp(logr),math.inf))
        else:r*=1-v;logr=math.log(r) if r else -math.inf
        j+=1
    d=WeightedDraw(np.r_[x,atoms[:j]],np.r_[(1-v0)*W,weights],dict(model=model,draw=index,seed=int(seed),residual_mass=r,first_moment_bound=2*r*e1/risk,second_moment_bound=2*r*e2/risk,moment_risk=risk,kept_mass=1-r,base_coefficient=v0,extra_atoms=j,log_residual_mass=logr,stick_method='log-complement' if stable_sticks else 'historical v2 beta',base_eabs=e1,base_e2=e2,concentration=alpha,approximation='normalized retained atoms; infinite residual separate',coupling='observed W stream0 same as BB; sticks2/atoms3 independent'))
    return d


def sample(data,draws=1000,seed=1,domain='real',variant='primary',fine=False,model='DP',base=None,concentration=None):
    x=sample_input(data,domain)
    if not isinstance(draws,int) or draws<1 or model not in ('BB','DP'):raise ValueError('valid model/count required')
    from .resources import config
    c=config();a,default_base=prior_spec(domain,variant,c);p=c['dp']
    base=base or default_base;a=a if concentration is None else float(concentration)
    if base.domain!=domain or a<=0 or not math.isfinite(a):raise ValueError('proper declared prior/domain required')
    return [group_draw(x,a if model=='DP' else 0,base,seed,j,error=p['absolute_moment_error']/(p['refinement_factor'] if fine else 1),risk=p['moment_risk_per_draw'],mass_limit=p['residual_mass'],cap=p['atom_cap']) for j in range(draws)]


def content(data,L,U,c=.9,alpha=1,base=None):
    x=np.asarray(data,float);base=base or Base()
    if x.ndim!=1 or not np.isfinite(x).all() or L>U or math.isnan(L) or math.isnan(U) or not 0<c<1 or alpha<=0 or not math.isfinite(alpha):raise ValueError('invalid content query')
    def mass(regions):
        total=0.;possible=False
        for lo,hi in regions:
            for l,r in base.regions:
                z,t=max(lo,l),min(hi,r)
                if z<t and (base.domain=='real' or t>0):
                    possible=True;total+=base.region_mass(z,t)
        if possible and total==0:raise ArithmeticError('positive base tail underflow; unresolved')
        return total
    inside=mass([(L,U)]);outside=mass([(-math.inf,L),(U,math.inf)])
    h=inside/(inside+outside);hout=outside/(inside+outside)
    k=int(np.count_nonzero((x>=L)&(x<=U)));a=k+alpha*h;b=len(x)-k+alpha*hout
    if a==0:q=0.
    elif b==0:q=1.
    else:q=float(beta.sf(c,a,b))
    return dict(a=a,b=b,probability=q,mean=a/(a+b),variance=a*b/((a+b)**2*(a+b+1)),base_mass=h,base_outside_mass=hout)
