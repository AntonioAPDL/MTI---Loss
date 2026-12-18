"""Fixed closed-action posterior probability and an opt-in common observed menu."""
import numpy as np
from scipy.stats import binom, norm


def observed_menu(data,count=467):
    x=np.sort(np.asarray(data,float));n=len(x)
    if (x.ndim!=1 or not n or not np.isfinite(x).all()
            or not isinstance(count,int) or not 1<=count<=n):
        raise ValueError('finite data and valid observed count required')
    pairs=sorted({(float(x[i]),float(x[j])) for i in range(n-count+1)
                  for j in range(i+count-1,n)},key=lambda p:(p[1]-p[0],p[0],p[1]))
    return np.asarray(pairs)


def _squared_min(lo,hi):
    return np.where((lo<=0)&(hi>=0),0,np.minimum(lo*lo,hi*hi))


def feasibility_bounds(draw,lower,upper,c,eta):
    s=draw.closed_interval_stats(lower,upper);p=np.asarray(s['mass']);d=np.asarray(s['displacement'])
    low=(p>=c)&(np.abs(d)<=eta*draw.sigma)&(p>0)
    high=low.copy()
    if draw.metadata.get('model')=='DP':
        r=draw.metadata['residual_mass'];m1=draw.metadata['first_moment_bound'];m2=draw.metadata['second_moment_bound']
        keep=1-r;pl=keep*p;pu=pl+r
        raw=keep*draw.interval_raw(lower,upper,1)
        mu0=keep*draw.mu;mulo,muhi=mu0-m1,mu0+m1
        raw2=keep*(draw.sigma**2+draw.mu**2)
        sdlo=np.sqrt(max(0,raw2-max(mulo*mulo,muhi*muhi)))
        sdhi=np.sqrt(max(0,raw2+m2-float(_squared_min(mulo,muhi))))
        # Four quotients safely bracket a signed first moment over positive mass.
        denom=np.maximum(pl,np.finfo(float).tiny)
        candidates=np.stack([(raw-m1)/denom,(raw-m1)/np.maximum(pu,np.finfo(float).tiny),
                             (raw+m1)/denom,(raw+m1)/np.maximum(pu,np.finfo(float).tiny)])
        dl=candidates.min(axis=0)-muhi;du=candidates.max(axis=0)-mulo
        low=(pl>=c)&(np.maximum(abs(dl),abs(du))<=eta*sdlo)&(pl>0)
        high=(pu>=c)&(np.sqrt(_squared_min(dl,du))<=eta*sdhi)&(pu>0)
    return low,high,p>=c,np.abs(d)<=eta*draw.sigma


def batch_mcse(values,chains):
    """Conservative batching approximation, not a finite-sample certificate."""
    if not isinstance(chains,int) or chains<1:raise ValueError('positive chain count required')
    v=np.asarray(values,float)
    if len(v)%chains or len(v)//chains<16:raise ValueError('insufficient balanced chain draws')
    a=v.reshape(chains,-1,*v.shape[1:]);n=a.shape[1]
    size=max(4,int(np.sqrt(n)));b=n//size
    blocks=a[:,:b*size].reshape(chains,b,size,*v.shape[1:]).mean(axis=2)
    within=blocks.var(axis=1,ddof=1).mean(axis=0)/(chains*b)
    between=a.mean(axis=1).var(axis=0,ddof=1)/chains if chains>1 else within
    return np.sqrt(np.maximum(within,between))


def joint_probability(draws,intervals,c=.9,eta=.1,chains=None):
    if chains is not None and (not isinstance(chains,int) or chains<1):raise ValueError('positive chain count required')
    if chains is None and any(d.metadata.get('model')=='DPM' for d in draws):
        raise ValueError('dependent DPM draws require explicit chain diagnostics; iid MC error is invalid')
    intervals=np.asarray(intervals,float)
    if intervals.shape==(2,):intervals=intervals[None,:]
    if (intervals.ndim!=2 or intervals.shape[1]!=2 or not np.isfinite(intervals).all()
            or (intervals[:,0]>intervals[:,1]).any() or not 0<c<1
            or not np.isfinite(eta) or eta<0 or not draws):raise ValueError('invalid probability query')
    values=[feasibility_bounds(d,intervals[:,0],intervals[:,1],c,eta) for d in draws]
    lo,hi,pm,dm=[np.stack([v[j] for v in values]) for j in range(4)]
    q=(lo+hi.astype(float))/2
    if chains:
        se=batch_mcse(q,chains);kind='batch/chain approximation for dependent draws'
    else:
        se=q.std(axis=0,ddof=1)/np.sqrt(len(q)) if len(q)>1 else np.full(q.shape[1],np.nan)
        kind='independent-draw standard error'
    return dict(joint_lower=lo.mean(axis=0),joint_upper=hi.mean(axis=0),
                content=pm.mean(axis=0),mean=dm.mean(axis=0),mcse=se,
                successes_lower=lo.sum(axis=0),successes_upper=hi.sum(axis=0),
                draws=len(draws),mcse_kind=kind,
                truncation_risk=sum(d.metadata.get('moment_risk',0.) for d in draws))


def common_decision(data,search_draws,check_draws,count=467,c=.9,eta=.1,
                    chains=None,quality=None,posterior_only=False):
    """Common finite menu, .99/.997 ladder, independent recheck, Range fallback.

    MCMC must have a passing target-level diagnostic gate supplied by the runner;
    its numerical recheck is approximate. No binomial-exact MCMC assertion.
    """
    x=np.sort(np.asarray(data,float));menu=observed_menu(x,count)
    search_seeds={d.metadata.get('seed') for d in search_draws}-{None}
    check_seeds={d.metadata.get('seed') for d in check_draws}-{None}
    if search_seeds&check_seeds or search_draws is check_draws:
        raise ValueError('independent search/check banks required')
    search=joint_probability(search_draws,menu,c,eta,chains)
    check=joint_probability(check_draws,menu,c,eta,chains)
    attempts=[];selected=None;status='rejected'
    for threshold in (.99,.997):
        eligible=np.flatnonzero(search['joint_lower']>=threshold)
        if not len(eligible):continue
        i=int(eligible[0])
        if chains:
            trustworthy=bool(quality and quality.get('passed') and quality.get('includes_functionals'))
            lower=check['joint_lower'][i]-norm.ppf(.99)*check['mcse'][i]
            passed=trustworthy and check['mcse'][i]<=.002 and lower>=.95
            status='accepted_approximate_mcmc_check' if passed else 'unresolved_mcmc' if not trustworthy or check['joint_upper'][i]>=.95 else 'rejected'
            minimum=None
        else:
            B=check['draws']
            minimum=next((k for k in range(B+1) if 2*binom.sf(k-1,B,.95)+check['truncation_risk']<=.02),B+1)
            passed=check['successes_lower'][i]>=minimum
            status='accepted_iid_check' if passed else 'unresolved_truncation' if check['successes_upper'][i]>=minimum else 'rejected'
        attempts.append(dict(candidate=i,search_threshold=threshold,
                             check_lower=float(check['joint_lower'][i]),check_upper=float(check['joint_upper'][i]),
                             mcse=float(check['mcse'][i]),status=status,minimum_successes=minimum))
        if passed:selected=i;break
    backup=selected is None
    endpoints=None if backup and posterior_only else [float(x[0]),float(x[-1])] if backup else menu[selected].tolist()
    backup_q=joint_probability(check_draws,x[[0,-1]],c,eta,chains)
    return dict(interval=endpoints,fallback=backup and not posterior_only,
                status='abstention' if endpoints is None else 'rank-independent Range backup' if backup else status,
                posterior_approved=not backup,attempts=attempts,menu=menu.tolist(),
                search_q_lower=search['joint_lower'].tolist(),search_q_upper=search['joint_upper'].tolist(),
                check_q_lower=check['joint_lower'].tolist(),check_q_upper=check['joint_upper'].tolist(),
                check_mcse=check['mcse'].tolist(),backup_q_lower=float(backup_q['joint_lower'][0]),
                backup_q_upper=float(backup_q['joint_upper'][0]),certificate='approximate MCMC' if chains else 'iid binomial plus residual-moment risk')
