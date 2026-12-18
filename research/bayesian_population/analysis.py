"""Paired dataset-level inference. Pure calculations, no fits or generators."""
import numpy as np
from scipy.optimize import brentq
from scipy.special import rel_entr
from scipy.stats import t,norm,binom


def kl_lower(mean,n,family=42,alpha=.025):
    if not 0<=mean<=1 or n<1 or family<1:raise ValueError('invalid bounded sample')
    if mean==0:return 0.
    if mean==1:return float(np.exp(-np.log(family/alpha)/n))
    return brentq(lambda q:n*(rel_entr(mean,q)+rel_entr(1-mean,1-q))-np.log(family/alpha),1e-100,mean)


def paired_limit(difference,alpha,side='upper'):
    d=np.asarray(difference,float)
    if len(d)<2 or not np.isfinite(d).all():raise ValueError('complete independent dataset pairs required')
    mean=float(d.mean());se=float(d.std(ddof=1)/np.sqrt(len(d)))
    return dict(mean=mean,se=se,limit=mean+(1 if side=='upper' else -1)*t.ppf(1-alpha,len(d)-1)*se,
                n=len(d),method='asymptotic paired Student; finite variance and tail stability required')


def coverage_interval(successes,n,alpha=.05):
    if not 0<=successes<=n or n<1:raise ValueError('invalid coverage count')
    p=successes/n;z=norm.ppf(1-alpha/2);den=1+z*z/n
    center=(p+z*z/(2*n))/den;half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return dict(rate=p,mcse=np.sqrt(p*(1-p)/n),lower=center-half,upper=center+half,n=n)


def design_power(n,family=42,q0=.95):
    cutoff=next(k for k in range(n+1) if kl_lower(k/n,n,family)>=q0)
    return dict(n=n,family=family,cutoff=cutoff,rate=cutoff/n,
                power_at_965=float(binom.sf(cutoff-1,n,.965)),power_at_970=float(binom.sf(cutoff-1,n,.97)))


def operational_contrast(width_model,width_reference,joint_model,joint_reference):
    w,r,j,k=[np.asarray(a,float) for a in (width_model,width_reference,joint_model,joint_reference)]
    if not(len(w)==len(r)==len(j)==len(k)) or not np.isfinite([w,r,j,k]).all():
        raise ValueError('100% available matched observations required for width claim')
    a=paired_limit(w-r,.0125/12);practical=paired_limit(w-.95*r,.0125/12)
    reliability=paired_limit(j-k,.0125/12,'lower')
    return dict(raw_width=a,practical_width=practical,paired_reliability=reliability,
                mean_width_ratio=float(w.mean()/r.mean()),
                common_floor=bool(kl_lower(j.mean(),len(j))>=.95 and kl_lower(k.mean(),len(k))>=.95),
                matched_reliability_screen=bool(reliability['limit']>=-.01),
                width_margin_screen=bool(practical['limit']<0))
