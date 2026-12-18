"""Bounded-NIG collapsed partition target and exact posterior-preserving moves.

See EXTENDED_DPM_THEORY.md. The finite blocked target is explicitly separate.
No generating population or scoring metadata is accepted by this module.
"""
from dataclasses import asdict
import math
import numpy as np
from scipy.special import gammaln, gammainc, gammaincc, logsumexp
from ..engines import Prior, generator, truncated_ig, component_posterior, collapsed_global_posterior
from ..distributions import MixtureDraw


def prior(name, domain):
    if name == 'fixed':
        return Prior(global_sd=0, mean_precision=2, variance_max=1)
    if name == 'original':
        return Prior(global_sd=1 if domain == 'positive' else 2,
                     variance_max=1 if domain == 'positive' else 4)
    raise ValueError('unregistered prior')


def log_z(a, b, p):
    """Log restricted IG mass; choose the well-conditioned Gamma tail."""
    a, b = np.broadcast_arrays(np.asarray(a, float), np.asarray(b, float))
    lo, hi = b / p.variance_max, b / p.variance_min
    left = gammainc(a, hi) - gammainc(a, lo)
    right = gammaincc(a, lo) - gammaincc(a, hi)
    z = np.where(gammainc(a, lo) < .5, left, right)
    if np.any(z <= 0) or not np.isfinite(z).all():
        raise ArithmeticError('unrepresentable restricted IG mass')
    return np.log(z)


def log_marginal(n, sums, squares, g, p):
    n, sums, squares = np.broadcast_arrays(np.asarray(n, float), sums, squares)
    k = p.mean_precision + n
    a = p.variance_shape + n/2
    # Centered identity avoids subtracting two large sums for tiny clusters.
    mean = np.divide(sums, n, out=np.zeros_like(sums, dtype=float), where=n>0)
    ss = np.where(n<=1,0.,squares - sums*mean)
    tol = 128*np.finfo(float).eps*np.maximum(1, np.abs(squares))
    if np.any(ss < -tol):
        raise ArithmeticError('negative cluster sum of squares')
    ss = np.maximum(ss, 0)
    b = p.variance_scale + .5*(ss + p.mean_precision*n*(mean-g)**2/k)
    value = (-n*.5*np.log(2*np.pi) + .5*np.log(p.mean_precision/k)
             + p.variance_shape*np.log(p.variance_scale)-gammaln(p.variance_shape)
             + gammaln(a)-a*np.log(b)+log_z(a,b,p)
             - log_z(p.variance_shape,p.variance_scale,p))
    return np.where(n == 0, 0., value)


def partition_log_target(x, labels, g, p):
    _, z = np.unique(labels, return_inverse=True)
    n = np.bincount(z); s = np.bincount(z,weights=x); t = np.bincount(z,weights=x*x)
    return float(len(n)*np.log(p.alpha)+gammaln(n).sum()+log_marginal(n,s,t,g,p).sum())


def split_proposal(x, members, i, j, g, p, rng=None, forced=None):
    """Sequential two-anchor proposal, with its exact log proposal mass.

    Deterministic sorted scan is used in both directions. forced maps each
    observation to side0/1 to evaluate the reverse probability for a merge.
    """
    sides = {int(i):0,int(j):1}; n=np.ones(2); s=np.array([x[i],x[j]]); t=s*s
    logq=0.
    for k in sorted(set(map(int,members))-{int(i),int(j)}):
        lp=np.log(n)+log_marginal(n+1,s+x[k],t+x[k]*x[k],g,p)-log_marginal(n,s,t,g,p)
        lp-=logsumexp(lp)
        side=int(forced[k]) if forced is not None else int(rng.random() >= np.exp(lp[0]))
        logq+=float(lp[side]);sides[k]=side;n[side]+=1;s[side]+=x[k];t[side]+=x[k]*x[k]
    return sides,logq


class Collapsed:
    def __init__(self, data, domain, p, seed, chain, splitmerge=False, native=False):
        self.p=p;self.domain=domain
        data=np.asarray(data,float);self.x=(data-p.offset)/p.anchor
        if domain=='positive':
            if np.any(self.x<=0):raise ValueError('positive support required')
            self.x=np.log(self.x)
        if self.x.ndim!=1 or len(self.x)<2 or not np.isfinite(self.x).all():raise ValueError('finite observations required')
        self.rng=generator(seed,chain);self.splitmerge=splitmerge;self.native=native
        self.g=p.center+([-2,-.5,.5,2][chain%4])*p.global_sd
        order=np.argsort(self.x);z=np.zeros(len(data),int)
        groups=[1,4,8,8][chain%4]
        z[order]=np.arange(len(data))*groups//len(data)
        if chain%4==3:z=self.rng.integers(0,groups,len(data))
        self.labels=z;self.proposals=0;self.accepts=0;self._stats()

    def _stats(self):
        self.n=np.bincount(self.labels,minlength=len(self.x)).astype(float)
        self.s=np.bincount(self.labels,weights=self.x,minlength=len(self.x))
        self.t=np.bincount(self.labels,weights=self.x*self.x,minlength=len(self.x))

    def slice_global(self):
        if self.p.global_sd==0:return
        active=self.n>0;p=self.p
        def logp(g):return float(-.5*((g-p.center)/p.global_sd)**2+log_marginal(self.n[active],self.s[active],self.t[active],g,p).sum())
        height=logp(self.g)+np.log(self.rng.random());width=p.global_sd
        left=self.g-width*self.rng.random();right=left+width
        j=int(self.rng.integers(0,64));k=63-j
        while j and logp(left)>height:left-=width;j-=1
        while k and logp(right)>height:right+=width;k-=1
        for _ in range(10000):
            cand=self.rng.uniform(left,right)
            if logp(cand)>=height:self.g=cand;return
            if cand<self.g:left=cand
            else:right=cand
        raise ArithmeticError('slice shrink cap')

    def step(self):
        x=self.x;p=self.p
        # Rebase sufficient statistics from the actual partition every sweep.
        # Checkpoint restore and uninterrupted execution therefore begin from
        # the same sums; incremental subtraction error cannot accumulate.
        self._stats()
        if self.native:
            from .fast import sweep
            sweep(self)
            if self.splitmerge:self.split_merge()
            self.slice_global();return
        for i in self.rng.permutation(len(x)):
            old=self.labels[i];y=x[i];self.n[old]-=1;self.s[old]-=y;self.t[old]-=y*y
            # Reset sufficient statistics for truly empty groups, never weights.
            if self.n[old]==0:self.s[old]=self.t[old]=0.
            elif self.n[old]==1:
                remaining=np.flatnonzero((self.labels==old)&(np.arange(len(x))!=i))
                value=x[int(remaining[0])];self.s[old]=value;self.t[old]=value*value
            active=np.flatnonzero(self.n);new=int(np.flatnonzero(self.n==0)[0])
            ids=np.r_[active,new];ns=self.n[ids];ss=self.s[ids];ts=self.t[ids]
            lp=np.log(np.r_[ns[:-1],p.alpha])+log_marginal(ns+1,ss+y,ts+y*y,self.g,p)-log_marginal(ns,ss,ts,self.g,p)
            prob=np.exp(lp-logsumexp(lp));chosen=int(np.searchsorted(np.cumsum(prob),self.rng.random(),side='right'))
            if chosen==len(ids):raise ArithmeticError('allocation CDF roundoff')
            new=int(ids[chosen]);self.labels[i]=new;self.n[new]+=1;self.s[new]+=y;self.t[new]+=y*y
        if self.splitmerge:self.split_merge()
        self.slice_global()

    def split_merge(self):
        i,j=map(int,self.rng.choice(len(self.x),2,replace=False));a,b=self.labels[[i,j]]
        members=np.flatnonzero((self.labels==a)|(self.labels==b));candidate=self.labels.copy()
        self.proposals+=1
        proposal=split_proposal
        if self.native:
            from .fast import proposal
        if a==b:
            sides,logq=proposal(self.x,members,i,j,self.g,self.p,self.rng)
            new=int(np.flatnonzero(self.n==0)[0])
            for k,side in sides.items():candidate[k]=a if side==0 else new
            correction=-logq
        else:
            forced={int(k):int(self.labels[k]==b) for k in members}
            _,logq=proposal(self.x,members,i,j,self.g,self.p,forced=forced)
            candidate[self.labels==b]=a;correction=logq
        ratio=partition_log_target(self.x,candidate,self.g,self.p)-partition_log_target(self.x,self.labels,self.g,self.p)+correction
        if np.log(self.rng.random())<min(0.,ratio):
            self.labels=candidate;self._stats();self.accepts+=1

    def state(self):
        return dict(labels=self.labels.tolist(),g=self.g,rng=self.rng.bit_generator.state,proposals=self.proposals,accepts=self.accepts)

    def restore(self,state):
        self.labels=np.asarray(state['labels'],int);self.g=state['g'];self.rng.bit_generator.state=state['rng'];self.proposals=state['proposals'];self.accepts=state['accepts'];self._stats()

    def population(self, seed, iteration, fine=False):
        """DP posterior reconstruction; sampler RNG is never consumed here."""
        p=self.p;rng=generator(seed,iteration,31);ids=np.flatnonzero(self.n);n=self.n[ids];s=self.s[ids];t=self.t[ids]
        k=p.mean_precision+n;means=s/n;ss=np.maximum(0,t-s*means)
        a=p.variance_shape+n/2;b=p.variance_scale+ss/2+p.mean_precision*n*(means-self.g)**2/(2*k)
        v=truncated_ig(rng,a,b,p.variance_min,p.variance_max)
        m=(p.mean_precision*self.g+s)/k+np.sqrt(v/k)*rng.normal(size=len(k))
        weights=rng.dirichlet(np.r_[n,p.alpha]);w=list(weights[:-1]);r=float(weights[-1]);m=list(m);v=list(v)
        # E kernel moments conditional on g, integrated over bounded IG.
        from .moments import conditional_moments
        eabs,e2=conditional_moments(self.g,p,self.domain)
        error=1e-10 if fine else 1e-8;risk=1e-8
        tail_rng=generator(seed,iteration,32);atom=0
        while r>1e-12 or 2*r*max(eabs,e2)/risk>error:
            if atom>=256:raise ArithmeticError('reconstruction atom cap')
            vv=float(truncated_ig(tail_rng,p.variance_shape,p.variance_scale,p.variance_min,p.variance_max))
            mm=self.g+np.sqrt(vv/p.mean_precision)*tail_rng.normal();stick=tail_rng.beta(1,p.alpha)
            if not 0<stick<1:raise ArithmeticError('degenerate reconstruction stick')
            w.append(r*stick);m.append(mm);v.append(vv);r*=1-stick;atom+=1
        d=MixtureDraw(w,m,v,self.domain,p.offset,p.anchor,dict(model='collapsed-DPM',residual_mass=r,first_moment_bound=2*r*eabs/risk,second_moment_bound=2*r*e2/risk,moment_risk=risk,iteration=iteration,base_global=self.g,occupied=len(n)))
        return d,dict(g=self.g,occupancy=len(n),empty_weight=float(sum(w[len(n):])),empty_second_share=float(np.dot(np.asarray(d.weights)[len(n):],d.loc[len(n):]**2+d.variance[len(n):])/np.dot(d.weights,d.loc**2+d.variance)) if self.domain=='real' else float(np.dot(np.asarray(d.weights)[len(n):],np.exp(2*d.loc[len(n):]+2*d.variance[len(n):]))/np.dot(d.weights,np.exp(2*d.loc+2*d.variance))),occupied_max_variance=float(max(v[:len(n)])),terminal=r,split_accepts=self.accepts,split_proposals=self.proposals)


class Blocked(Collapsed):
    """Same finite last-stick-one target as engines.dpm; marginal g block."""
    def __init__(self,data,domain,p,seed,chain,K=20):
        super().__init__(data,domain,p,seed,chain);self.K=K
        self.v=truncated_ig(self.rng,np.full(K,p.variance_shape),np.full(K,p.variance_scale),p.variance_min,p.variance_max)
        self.m=self.g+np.sqrt(self.v/p.mean_precision)*self.rng.normal(size=K)
        self.w=np.ones(K)/K;self.labels%=K;self._stats()

    def step(self):
        p=self.p;x=self.x;K=self.K;rng=self.rng
        lp=np.log(self.w)[None,:]-.5*(np.log(2*np.pi*self.v)+(x[:,None]-self.m)**2/self.v)
        prob=np.exp(lp-logsumexp(lp,axis=1)[:,None]);self.labels=(rng.random(len(x))[:,None]>np.cumsum(prob,axis=1)).sum(axis=1)
        if np.any(self.labels>=K):raise ArithmeticError('blocked allocation CDF roundoff')
        n,k,m,a,b=component_posterior(x,self.labels,K,self.g,p)
        self.v=truncated_ig(rng,a,b,p.variance_min,p.variance_max)
        sums=np.bincount(self.labels,weights=x,minlength=K)
        center,varg=collapsed_global_posterior(n,sums,self.v,p)
        self.g=center+(np.sqrt(varg)*rng.normal() if varg else 0.)
        m=(p.mean_precision*self.g+sums)/k
        self.m=m+np.sqrt(self.v/k)*rng.normal(size=K)
        sticks=rng.beta(1+n[:-1],p.alpha+np.cumsum(n[::-1])[::-1][1:])
        if np.any(sticks>=1):raise ArithmeticError('blocked degenerate stick')
        self.w=np.r_[sticks,1.]*np.r_[1.,np.cumprod(1-sticks)];self._stats()

    def state(self):return dict(super().state(),m=self.m.tolist(),v=self.v.tolist(),w=self.w.tolist())

    def restore(self,state):
        super().restore(state);self.m=np.array(state['m']);self.v=np.array(state['v']);self.w=np.array(state['w'])

    def population(self,seed,iteration,fine=False):
        n=np.bincount(self.labels,minlength=self.K);d=MixtureDraw(self.w,self.m,self.v,self.domain,self.p.offset,self.p.anchor,dict(model='finite-blocked-DPM',terminal_weight=float(self.w[-1])))
        second=self.m**2+self.v if self.domain=='real' else np.exp(2*self.m+2*self.v)
        return d,dict(g=self.g,occupancy=int(np.count_nonzero(n)),empty_weight=float(self.w[n==0].sum()),empty_second_share=float((self.w*second)[n==0].sum()/np.dot(self.w,second)),occupied_max_variance=float(self.v[n>0].max()),terminal=float(self.w[-1]),split_accepts=0,split_proposals=0)
