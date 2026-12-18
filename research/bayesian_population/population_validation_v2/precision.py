"""Finite-look iid confidence accounting; no MCMC/binomial substitution."""
import math
import numpy as np
from scipy.stats import beta,binom


def bernoulli_bounds(lower,upper,alpha):
    l=np.asarray(lower);u=np.asarray(upper)
    if l.shape!=u.shape or l.ndim!=1 or not len(l) or not np.isin(l,[0,1]).all() or not np.isin(u,[0,1]).all() or np.any(l>u) or not 0<alpha<1:raise ValueError('ordered iid Bernoulli bounds required')
    n=len(l);k=int(l.sum());j=int(u.sum())
    return (0. if k==0 else float(beta.ppf(alpha,k,n-k+1)),1. if j==n else float(beta.isf(alpha,j+1,n-j)))


def bounded_mean_bounds(lower,upper,alpha):
    l=np.asarray(lower,float);u=np.asarray(upper,float)
    if l.shape!=u.shape or l.ndim!=1 or not len(l) or not np.isfinite([l,u]).all() or (l<0).any() or (u>1).any() or (l>u).any() or not 0<alpha<1:raise ValueError('ordered bounded means required')
    pad=math.sqrt(math.log(1/alpha)/(2*len(l)))
    return max(0,float(l.mean())-pad),min(1,float(u.mean())+pad)


def adaptive_check(lower,upper,*,search_seed,check_seed,residual_risk,attempt=0,kind='bernoulli'):
    from .resources import config
    d=config()['decision']
    if kind=='RB':raise RuntimeError('RB floating numerical kernel is diagnostic only; approval disabled')
    if search_seed==check_seed or not 0<=attempt<d['max_attempts'] or residual_risk<0 or residual_risk>d['residual_risk_reserve']:raise ValueError('independence/attempt/residual allocation invalid')
    # Caller must provide a preselected fixed candidate and chronological iid
    # observations. It may not select a new candidate from this check array.
    func=bernoulli_bounds if kind=='bernoulli' else bounded_mean_bounds if kind=='RB' else None
    if func is None:raise ValueError('unsupported iid variable')
    alpha=d['acceptance_alpha']/(d['max_attempts']*len(d['looks']));rows=[]
    for n in d['looks']:
        if len(lower)<n:break
        lo,hi=func(lower[:n],upper[:n],alpha);status='accepted' if lo>=d['target'] else 'rejected' if hi<d['target'] else 'unresolved'
        rows.append(dict(draws=n,lower=lo,upper=hi,status=status,look_alpha=alpha))
        if status!='unresolved':break
    return dict(status=rows[-1]['status'] if rows else 'unresolved_insufficient_draws',looks=rows,acceptance_risk_bound=d['acceptance_alpha']+d['residual_risk_reserve'],kind=kind)


def quantile_bracket(values,p,confidence=.95):
    x=np.sort(np.asarray(values,float));n=len(x)
    if n<2 or not np.isfinite(x).all() or not 0<p<1:raise ValueError('finite iid sample required')
    a=(1-confidence)/2;low=int(binom.ppf(a,n,p));high=int(binom.ppf(1-a,n,p))+1
    # Conservative order-statistic inversion, ties never randomized away.
    return [float(x[max(0,low-1)]),float(x[min(n-1,high-1)])]
