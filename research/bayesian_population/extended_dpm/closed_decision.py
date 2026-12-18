"""Separate target-specific MCMC closed-action audit, never IID certification."""
import json,time
from pathlib import Path
import numpy as np
from .worker import OUT,fixture,prior,load_chain,unpack
from ..comp_validation.native import queries
from ..decisions import observed_menu,batch_mcse
from ..diagnostics import assess
from ..storage import write_json,sha,seal


def bounds(d,intervals,c=.9,eta=.1):
    I=np.asarray(intervals,float).reshape(-1,2)
    if not np.isfinite(I).all() or np.any(I[:,0]>I[:,1]) or not 0<c<1 or not np.isfinite(eta) or eta<0:raise ValueError('finite ordered intervals and valid constraints required')
    points,inv=np.unique(I,return_inverse=True);q=queries(d,points);lo,hi=inv.reshape(-1,2).T
    mass=np.maximum(q[hi,0]-q[lo,0],q[lo,1]-q[hi,1]);raw=q[hi,2]-q[lo,2]
    r=float(d.metadata.get('residual_mass',0));keep=1-r
    if not 0<=r<1 or any(not np.isfinite(d.metadata.get(k,0)) or d.metadata.get(k,0)<0 for k in ['first_moment_bound','second_moment_bound']):raise ValueError('valid residual metadata required')
    # Stored residual moment bounds concern the untransformed kernel tail.
    t1=d.scale*float(d.metadata.get('first_moment_bound',0))+abs(d.offset)*r
    t2=d.scale*d.scale*float(d.metadata.get('second_moment_bound',0))+2*abs(d.offset)*d.scale*float(d.metadata.get('first_moment_bound',0))+d.offset*d.offset*r
    # Rescale the retained population explicitly. This accounts for its previous
    # normalization without incorrectly hiding r*observed moments in a base bound.
    mu0=keep*d.mu;second0=keep*(d.mu*d.mu+d.sigma*d.sigma)
    eps0=1e-12;eps1=1e-12*(1+abs(d.mu));eps2=1e-12*(1+second0)
    pl=keep*mass-eps0;pu=np.minimum(1.,keep*mass+r+eps0)
    mlo,mhi=mu0-t1-eps1,mu0+t1+eps1
    minmu2=0 if mlo<=0<=mhi else min(mlo*mlo,mhi*mhi)
    variance_lo=max(0.,second0-max(mlo*mlo,mhi*mhi)-eps2)
    variance_hi=second0+t2+eps2-minmu2
    if not np.isfinite(variance_hi) or variance_hi<=0:raise ArithmeticError('variance enclosure unresolved')
    lower=np.zeros(len(I),bool);upper=pu>=c;valid=pl>0
    if valid.any():
        a=keep*raw[valid]-t1-eps1;b=keep*raw[valid]+t1+eps1
        quotient=np.stack([a/pl[valid],a/pu[valid],b/pl[valid],b/pu[valid]])
        dl=quotient.min(axis=0)-mhi;du=quotient.max(axis=0)-mlo
        lower[valid]=(pl[valid]>=c)&(np.maximum(abs(dl),abs(du))<=eta*np.sqrt(variance_lo))
        mind=np.where((dl<=0)&(du>=0),0,np.minimum(abs(dl),abs(du)))
        upper[valid]=(pu[valid]>=c)&(mind<=eta*np.sqrt(variance_hi))
    return lower,upper


def evaluate(keys,I,limit=None):
    result=[];upper=[];risk=0.
    for key in keys:
        z,identity,metadata=load_chain(key);j=identity['job'];_,domain,_=fixture(j['fixture']);p=prior(j['prior'],domain)
        count=len(z['draw_ids']) if limit is None else min(limit,len(z['draw_ids']));a=[];b=[]
        for i in range(count):
            d=unpack(z,i,domain,p,metadata[i]['population']);lo,hi=bounds(d,I);a.append(lo);b.append(hi);risk+=d.metadata.get('moment_risk',0)
        result.append(a);upper.append(b)
    return np.asarray(result,bool),np.asarray(upper,bool),risk


def audit(job):
    out=OUT/'closed-decisions'/job['key'];out.mkdir(parents=True,exist_ok=False)
    if len(job['search_keys'])!=4 or len(job['check_keys'])!=4 or len(job['state_keys'])!=2:raise ValueError('two independent four-chain banks required')
    for state_key,keys in zip(job['state_keys'],[job['search_keys'],job['check_keys']]):
        state=json.loads((OUT/job.get('state_directory','diagnostics')/state_key/'summary.json').read_text())
        if not state['passed']:raise RuntimeError('population/state qualification required in BOTH independent banks')
        if set(state['job']['chain_keys'])!=set(keys):raise ValueError('state gate belongs to different chains')
    if set(job['search_keys'])&set(job['check_keys']):raise ValueError('independent banks required')
    identities=[[json.loads((OUT/'chains'/k/'identity.json').read_text()) for k in keys] for keys in [job['search_keys'],job['check_keys']]]
    coordinates=[{(a['seed'],a['job']['chain']) for a in bank} for bank in identities]
    if coordinates[0]&coordinates[1] or any(len(a)!=4 for a in coordinates):raise ValueError('duplicated random streams')
    if len({a['data_sha256'] for bank in identities for a in bank})!=1:raise ValueError('banks use different observations')
    if job['sampler']=='blocked':
        checks=json.loads((OUT/'truncation.json').read_text())
        if not any(a['fixture']==job['fixture'] and a['prior']==job['prior'] and a['passed'] for a in checks):raise RuntimeError('blocked K20/K40 truncation qualification required')
    x,_,_=fixture(job['fixture']);menu=observed_menu(x,int(np.ceil(.934*len(x))))
    search,_,searchrisk=evaluate(job['search_keys'],menu,limit=1024);searchq=search.mean(axis=(0,1));candidates=[]
    for threshold in [.99,.997]:
        eligible=np.flatnonzero(searchq>=threshold)
        if len(eligible) and int(eligible[0]) not in candidates:candidates.append(int(eligible[0]))
    write_json(out/'selected-before-check.json',dict(menu=menu.tolist(),search_q=searchq.tolist(),candidates=candidates,search_bank_residual_union_risk=searchrisk,search_retained_per_chain=1024))
    if candidates:
        from .targets import fine_draws
        refinement=[]
        for key in job['check_keys']:
            z,identity,metadata=load_chain(key);_,domain,_=fixture(job['fixture']);p=prior(job['prior'],domain)
            ids=np.linspace(0,len(z['draw_ids'])-1,16,dtype=int)
            for i,(coarse,fine) in fine_draws(key,ids).items():
                saved=unpack(z,i,domain,p,metadata[i]['population'])
                parity=np.array_equal(coarse.weights,saved.weights) and np.array_equal(coarse.loc,saved.loc) and np.array_equal(coarse.variance,saved.variance)
                lo,hi=bounds(coarse,menu[candidates]);fl,fh=bounds(fine,menu[candidates])
                compatible=bool(np.all(~lo|fh) and np.all(~fl|hi))
                refinement.append(dict(chain=identity['job']['chain'],draw=i,replay_parity=bool(parity),event_enclosures_compatible=compatible,mean_change=abs(coarse.mu-fine.mu),SD_change=abs(coarse.sigma-fine.sigma)))
        write_json(out/'refinement.json',refinement)
        if not all(r['replay_parity'] and r['event_enclosures_compatible'] for r in refinement):raise ArithmeticError('closed-action coupled reconstruction audit failed')
        lower,upper,risk=evaluate(job['check_keys'],menu[candidates]);np.savez_compressed(out/'indicators.npz',lower=lower,upper=upper)
        gate=assess(lower.astype(float),[f'candidate{i}' for i in candidates],out/'rank',includes_functionals=True)
        B=lower.shape[1];mcse=batch_mcse(lower.reshape(-1,len(candidates)).astype(float),4);attempts=[];chosen=None
        for k,(index,row) in enumerate(zip(candidates,gate['variables'])):
            q=float(lower[:,:,k].mean());se=max(float(mcse[k]),row['mcse_mean'] or 0);variable=bool(0<q<1)
            meaness=min(4*B,q*(1-q)/(se*se)) if variable and se>0 else 0
            precision=bool(variable and row['rhat'] is not None and row['rhat']<=1.01 and row['ess_bulk'] is not None and row['ess_bulk']>=1000 and meaness>=1000 and se<=.005)
            passed=bool(precision and q-2.576*se>=.95)
            attempts.append(dict(candidate=index,q_lower=q,q_upper=float(upper[:,:,k].mean()),mcse=se,mean_indicator_ESS=meaness,rank=row,probability_precision_passed=precision,passed=passed,approximate_lower=q-2.576*se,tail_ESS_role='reported; binary quantile-tail ESS not an approval criterion'))
            if passed and chosen is None:chosen=index
        rec=dict(job=job,probability_qualified=any(a['probability_precision_passed'] for a in attempts),posterior_approved=chosen is not None,interval=menu[chosen].tolist() if chosen is not None else x[[0,-1]].tolist(),fallback=chosen is None,attempts=attempts,check_bank_residual_union_risk=risk,criterion='asymptotic dependence-aware MCMC; NO IID binomial/finite-sample guarantee',shortest_feasible_certified=False)
    else:rec=dict(job=job,posterior_approved=False,interval=x[[0,-1]].tolist(),fallback=True,attempts=[],reason='no search candidate',criterion='asymptotic dependence-aware MCMC; NO IID binomial guarantee',shortest_feasible_certified=False)
    write_json(out/'summary.json',rec);seal(out,dict(source_sha256=sha(Path(__file__)),scope='qualified optional closed-action research audit'));return rec
