"""Bounded independent measurements. Fits never import pilot truth."""
import json,math,time,resource
from pathlib import Path
from fractions import Fraction as R
import numpy as np
from scipy.stats import beta,binom
from .resources import directory,inputs,config,ROOT
from .weighted import IntegerSweep
from .dp import sample,Base,prior_spec,content
from .precision import quantile_bracket
from ..comp_validation.weighted import ExactSweep
from ..comp_validation.dp_diagnostic import restore
from ..comp_validation.portable import encode
from ..storage import write_json as _write_json,sha,seal,verify
from ..inference import save_fit
from ..engines import generator

FIELDS=['L','U','width','price','displacement','standardized_displacement','closed_mass']

def write_json(path,value):
    """Explicit numpy/infinity metadata conversion; NaN remains a failure."""
    return _write_json(path,encode(value))


def output(label):
    p=directory()/label;p.mkdir(exist_ok=False);return p


def arrays(ds,etas=None):
    etas=config()['etas']+[math.inf] if etas is None else etas
    a=[];ties=[]
    for d in ds:
        r=IntegerSweep(d).path(etas);a.append([[r0[k] for k in FIELDS] for r0 in r]);ties.append([r0['tie'] for r0 in r])
    return np.array(a),np.array(ties)


def matched(ds,label,out,rational_count=None):
    rows=[];etas=config()['etas']+[math.inf]
    for name,cls in [('integer',IntegerSweep),('rational',ExactSweep)]:
        used=ds if name=='integer' or rational_count is None else ds[:rational_count]
        start=time.perf_counter();cpu=time.process_time();results=[];bits=[]
        for d in used:
            solver=cls(d);results.append(solver.path(etas));bits.append(getattr(solver,'bitlength',0))
        rec=dict(label=label,backend=name,draws=len(used),solves=13*len(used),cpu_seconds=time.process_time()-cpu,wall_seconds=time.perf_counter()-start,maximum_bitlength=max(bits),max_RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        rows.append(rec)
        if name=='integer':first=results
        else:
            for a,b in zip(first,results):
                for r,s in zip(a,b):
                    for k in ['support_ids','tied_support_ids','optimal_cell_constraints','start_rational','closed_mass','closed_displacement','L','U','width','displacement']:
                        if r[k]!=s[k]:raise AssertionError((label,k,r[k],s[k]))
            rows[-1]['full_exact_equivalence']=True
        print(rec,flush=True)
    write_json(out/(label+'-timing.json'),rows)
    return first,rows


def exact():
    out=output('exact');timings=[];summary=[]
    root=inputs()/'engineering-rehearsal-release'
    for model in ['BB','DP']:
        banks=[('coarse',root/model/'draws.npz')]+([('fine',root/model/'refinement/draws.npz')] if model=='DP' else [])
        previous=None
        for tier,p in banks:
            bank=dict(np.load(p));ds=[restore(bank,j,model) for j in range(1000)]
            result,rows=matched(ds,f'historical-{model}-{tier}',out);timings+=rows
            a=np.array([[[r[k] for k in FIELDS] for r in rs] for rs in result]);np.savez_compressed(out/f'{model}-{tier}.npz',values=a)
            if previous is not None:summary.append(dict(label='historical-DP-refinement',draws=1000,max_scaled=float(np.max(abs(a[:,:,:4]-previous[:,:,:4])/np.array([d.sigma for d in ds])[:,None,None])),source_sha256=sha(p)))
            previous=a
    # Historical positive bank stored by the v1 sampler; do not re-normalize.
    for tier in ['coarse','fine']:
        p=inputs()/f'cv1/positive-dp/{tier}/draws.npz';bank=dict(np.load(p));ds=[restore(bank,j) for j in range(64)]
        rs,rows=matched(ds,f'historical-positive-{tier}',out);timings+=rows
        aa=np.array([[[r[k] for k in FIELDS] for r in rr] for rr in rs])
        if tier=='coarse':prev=aa
        else:summary.append(dict(label='historical-positive-refinement',draws=64,max_scaled=float(np.max(abs(aa[:,:,:4]-prev[:,:,:4])/np.array([d.sigma for d in ds])[:,None,None])),source_sha256=sha(p)))
    # Matched 64 saved n500 costs, same draw IDs as v1 (not projections).
    for law in ['normal','heavy']:
        for model in ['BB','DP']:
            p=inputs()/f'cv1/weighted-cost-v3/{law}-{model}/draws.npz'
            if not p.exists():p=inputs()/f'cv1/weighted-cost/{law}-{model}/draws.npz'
            bank=dict(np.load(p));ds=[restore(bank,j,model) for j in range(64)];rs,rows=matched(ds,f'saved500-{law}-{model}',out);timings+=rows
    write_json(out/'summary.json',dict(refinement=summary,timing=timings,passed=all(r['max_scaled']<=1e-6 for r in summary)))


def fixtures():
    for law,domain in [('normal','real'),('heavy','positive')]:
        for n in [100,500]:
            p=inputs()/f'engineering-benchmark-v3/{law}-{n}/parameters.npz';yield f'{law}{n}',domain,np.load(p)['data']
    yield 'remote100','positive',np.r_[np.linspace(.2,2,99),101.]
    yield 'lattice100','real',np.repeat([-2.,-1.,0.,1.,2.],20)


def identities():
    out=output('identities-r2');c=config();B=c['identity_draws'];rows=[];tests=100;delta=c['identity_simultaneous_alpha']/tests;pad=math.sqrt(math.log(2/delta)/(2*B))
    for f,domain,x in list(fixtures())[:4]:
        seed=int(generator(c['seeds']['identity'],len(x),int(domain=='positive')).bit_generator.random_raw());ds=sample(x,B,seed,domain);base=prior_spec(domain)[1];A=len(x)+1
        intervals=[(-1,1),(.5,2),(10,100)] if domain=='real' else [(0,1),(.5,3),(10,100)]
        vals=[]
        for L,U in intervals:
            s=content(x,L,U,base=base);p=np.array([d.interval_raw(L,U,0) for d in ds]);err=abs(float(p.mean())-s['mean'])
            ks=max(abs(float(np.mean(p<=q))-float(beta.cdf(q,s['a'],s['b']))) for q in [.1,.5,.9,.95,.99])
            rows.append(dict(fixture=f,target=f'p[{L},{U}]',draws=B,estimate=float(p.mean()),analytic=s['mean'],absolute_error=err,simultaneous_bound=pad,ks_grid_error=ks,passed=err<=pad+1e-10 and ks<=pad+1e-10,kind='bounded Hoeffding + grid CDF; residual <=1e-8/moment controls'))
        H1=(x.sum()+base.moment(1))/A;H2=((x*x).sum()+base.moment(2))/A;H4=((x**4).sum()+base.moment(4))/A
        for target,v,expected,var in [('mean',np.array([d.mu for d in ds]),H1,(H2-H1*H1)/(A+1)),('raw_second',np.array([d.sigma*d.sigma+d.mu*d.mu for d in ds]),H2,(H4-H2*H2)/(A+1))]:
            bound=math.sqrt(max(0,var)/(B*delta));err=abs(float(v.mean())-expected)
            rows.append(dict(fixture=f,target=target,draws=B,estimate=float(v.mean()),analytic=float(expected),absolute_error=err,simultaneous_bound=bound,passed=err<=bound+1e-8,kind='Chebyshev (finite H g²), conservative; analytic not MC tail plausibility'))
        s2=np.array([d.sigma*d.sigma for d in ds]);expected=(H2-H1*H1)*A/(A+1)
        # Jensen sigma^4 <= F[(Y-H1)^4], a safe second moment bound.
        H3=(np.sum(x**3)+base.moment(3))/A;central4=H4-4*H1*H3+6*H1*H1*H2-3*H1**4;bound=math.sqrt(max(0,central4)/(B*delta))
        rows.append(dict(fixture=f,target='variance',draws=B,estimate=float(s2.mean()),analytic=float(expected),absolute_error=abs(float(s2.mean())-expected),simultaneous_bound=bound,passed=abs(float(s2.mean())-expected)<=bound+1e-8,kind='Chebyshev + Jensen fourth-moment bound'))
        v=np.array([d.metadata['base_coefficient'] for d in ds]);rows.append(dict(fixture=f,target='base_coefficient',draws=B,estimate=float(v.mean()),analytic=1/A,absolute_error=abs(float(v.mean())-1/A),simultaneous_bound=pad,passed=abs(float(v.mean())-1/A)<=pad,kind='bounded Hoeffding'))
        np.savez_compressed(out/f'{f}-linear.npz',data=x,mu=np.array([d.mu for d in ds]),sigma=np.array([d.sigma for d in ds]),base_coefficient=v)
        write_json(out/f'{f}-rows.json',[r for r in rows if r['fixture']==f])
        print(f,flush=True)
    write_json(out/'rows.json',rows);write_json(out/'summary.json',dict(passed=all(r['passed'] for r in rows),rows=len(rows),family_alpha=.001,allocated_tests=tests,residual_union_max=4*B*1e-8))


def precision(a,scale):
    rows=[]
    for k,name in enumerate(FIELDS[:6]):
        for j,eta in enumerate(config()['etas']+[math.inf]):
            v=a[:,j,k];s=1. if name=='standardized_displacement' else scale
            se=float(v.std(ddof=1)/math.sqrt(len(v))/s);brackets=[quantile_bracket(v,p) for p in [.025,.975]];width=max(b[1]-b[0] for b in brackets)/s
            constant=bool(np.ptp(v)==0)
            proven=(name in ('displacement','standardized_displacement') and eta==0) or (name=='price' and (math.isinf(eta) or R(float(eta))**2*R(.9)>=1-R(.9)))
            rows.append(dict(target=name,eta=eta,draws=len(v),mean_mcse_scaled=se,quantile_bracket_width_scaled=width,passed=se<=.01 and width<=.1 and (not constant or proven),empirical_constant=constant,constant_proven=proven,brackets=brackets))
    return rows


def refinement():
    out=output('refinement');c=config();rows=[]
    for index,(f,domain,x) in enumerate(fixtures()):
        dest=out/f;dest.mkdir();seed=int(generator(c['seeds']['refinement'],index).bit_generator.random_raw());start=time.perf_counter();cpu=time.process_time()
        ds=sample(x,1000,seed,domain);fine=sample(x,1000,seed,domain,fine=True);fit_cpu=time.process_time()-cpu
        save_fit({'draws':ds},dest/'coarse');save_fit({'draws':fine},dest/'fine');np.save(dest/'data.npy',x)
        p0=time.process_time();a,ta=arrays(ds);b,tb=arrays(fine);pathcpu=time.process_time()-p0
        np.savez_compressed(dest/'paths.npz',coarse=a,fine=b,coarse_ties=ta,fine_ties=tb,fields=FIELDS)
        err=np.max(abs(a[:,:,:4]-b[:,:,:4]),axis=(0,1))/np.std(x);p=precision(a,np.std(x));write_json(dest/'precision1000.json',encode(p))
        stages=[dict(draws=1000,passed=all(r['passed'] for r in p))]
        # Genuine unresolved refinement stops MC expansion for that fixture.
        if max(err)<=1e-6:
            for B in [2000,4000]:
                if stages[-1]['passed']:break
                # Same per-draw coordinates preserve prefix; no truth available.
                ds=sample(x,B,seed,domain);a,ta=arrays(ds);p=precision(a,np.std(x));write_json(dest/f'precision{B}.json',encode(p));stages.append(dict(draws=B,passed=all(r['passed'] for r in p)))
        row=dict(fixture=f,domain=domain,n=len(x),seed=seed,draws=1000,maximum_scaled=dict(zip(FIELDS[:4],map(float,err))),endpoint_refinement_passed=max(err[:2])<=1e-6,width_price_refinement_passed=max(err[2:])<=1e-6,precision_stages=stages,precision_passed=stages[-1]['passed'],fit_CPU_seconds=fit_cpu,initial_paths_CPU_seconds=pathcpu,total_CPU_seconds=time.process_time()-cpu,wall_seconds=time.perf_counter()-start,coarse_max_residual=max(d.metadata['residual_mass'] for d in ds),fine_max_residual=max(d.metadata['residual_mass'] for d in fine),tied_rows=int(ta.sum()),qualified=False)
        row['qualified']=row['endpoint_refinement_passed'] and row['width_price_refinement_passed'] and row['precision_passed'];rows.append(row);write_json(dest/'summary.json',row);print(row,flush=True)
    write_json(out/'summary.json',dict(rows=rows,passed=all(r['qualified'] for r in rows),width_only_passed=all(r['width_price_refinement_passed'] and r['precision_passed'] for r in rows)))


def priors():
    out=output('priors');c=config();rows=[]
    chosen=[list(fixtures())[i] for i in [1,3,4]]
    for fi,(f,domain,x) in enumerate(chosen):
        for variant in c['priors']:
            alpha,base=prior_spec(domain,variant);A=len(x)+alpha;B=64;seed=int(generator(c['seeds']['prior'],fi).bit_generator.random_raw());ds=sample(x,B,seed,domain,variant);a,ties=arrays(ds);bbds=sample(x,B,seed,domain,model='BB');ba,_=arrays(bbds);expected=(x.sum()+alpha*base.moment(1))/A
            tail=[]
            for threshold in [10.,100.]:
                try:
                    restricted=base.restrict(threshold,math.inf);tail.append(dict(threshold=threshold,mass=restricted.mass(),first=restricted.raw(1),second=restricted.raw(2),status='representable'))
                except ArithmeticError:
                    from scipy.stats import norm
                    tail.append(dict(threshold=threshold,mass=None,first=None,second=None,log_mass=float(norm.logsf((threshold-base.offset)/(base.anchor*base.sd))),status='below binary64 range; not exact zero'))
            row=dict(fixture=f,domain=domain,variant=variant,alpha=alpha,base_sd=base.sd,draws=B,posterior_base_weight=alpha/A,base_moments={str(j):base.moment(j) for j in [1,2,4]},tail=tail,analytic_posterior_mean=float(expected),empirical_mean=float(np.mean([d.mu for d in ds])),empirical_sd=float(np.mean([d.sigma for d in ds])),W_eta01=float(np.median(a[:,4,2])),price_eta01=float(np.median(a[:,4,3])),paired_BB_W_difference=float(np.mean(a[:,4,2]-ba[:,4,2])),paired_BB_price_difference=float(np.mean(a[:,4,3]-ba[:,4,3])),paired_BB_mean_difference=float(np.mean([d.mu-b.mu for d,b in zip(ds,bbds)])),endpoint_tied_rows=int(ties.sum()),scope='paired engineering sensitivity, not outcome-selected prior or qualified endpoint posterior')
            rows.append(row)
        print(f,flush=True)
    write_json(out/'rows.json',rows)
    from .dp import group_draw
    from ..decisions import joint_probability
    prior_rows=[]
    for di,domain in enumerate(['real','positive']):
        for vi,variant in enumerate(c['priors']):
            alpha,base=prior_spec(domain,variant);seed=int(generator(c['seeds']['prior'],10,di,vi).bit_generator.random_raw())
            ds=[group_draw([],alpha,base,seed,j) for j in range(64)];a,t=arrays(ds);I=[-2.,2.] if domain=='real' else [0.,3.];q0=joint_probability(ds,I)
            prior_rows.append(dict(domain=domain,variant=variant,draws=64,mu_quantiles=np.quantile([d.mu for d in ds],[.025,.5,.975]).tolist(),SD_quantiles=np.quantile([d.sigma for d in ds],[.025,.5,.975]).tolist(),W_median=float(np.median(a[:,4,2])),price_median=float(np.median(a[:,4,3])),free_tilt_quantiles=np.quantile(a[:,-1,5],[.025,.5,.975]).tolist(),fixed_interval=I,q_lower=float(q0['joint_lower'][0]),q_upper=float(q0['joint_upper'][0]),scope='prior prediction; rare high moments analytic, not captured by64 draws'))
    write_json(out/'prior-populations.json',prior_rows)


def q():
    from ..decisions import joint_probability,observed_menu,common_decision
    from .partition import rb
    from .precision import adaptive_check
    out=output('q');c=config();rows=[];decisions=[]
    for fi,(f,domain,x) in enumerate([list(fixtures())[i] for i in [1,3,4]]):
        base=prior_spec(domain)[1];s=int(generator(c['seeds']['q'],fi,0).bit_generator.random_raw());t=int(generator(c['seeds']['q'],fi,1).bit_generator.random_raw())
        # Fixed candidate chosen from observed quantiles only, independent of banks.
        interval=[float(np.min(x)),float(np.max(x))];actions=[interval,[float(np.quantile(x,.01)),float(np.quantile(x,.99))]]
        xs=np.sort(x);candidates=[[float(xs[(len(x)-k)//2]),float(xs[(len(x)-k)//2+k-1])] for k in range(int(.85*len(x)),len(x)+1)]
        for target in [.95,.99]:actions.append(min(candidates,key=lambda I:abs(content(x,*I,base=base)['probability']-target)))
        start=time.process_time();full=sample(x,768,s,domain);fitcpu=time.process_time()-start
        start=time.process_time();prob=joint_probability(full,actions);qcpu=time.process_time()-start
        from .closed import bank as exact_bank
        exact=exact_bank(full,actions);fine=sample(x,768,s,domain,fine=True);tight=exact_bank(fine,actions)
        fine_event=tight['lower']
        containment=bool(np.all(exact['lower']<=tight['upper']) and np.all(tight['lower']<=exact['upper']))
        exact_lower_parity=bool(np.array_equal(exact['lower'].sum(axis=0),prob['successes_lower']))
        exact_upper_parity=bool(np.array_equal(exact['upper'].sum(axis=0),prob['successes_upper']))
        for j,I in enumerate(actions):
            start=time.process_time();r=rb(x,I,768,t+j,base);cost=time.process_time()-start;analytic=content(x,*I,base=base)
            # Independent Hoeffding bounds on both bounded expectations, not
            # point-estimate equality; .001 / 12 comparisons per side.
            margin=math.sqrt(math.log(48/.001)/(2*768));difference=abs(float(prob['joint_lower'][j])-r['lower']);ok=difference<=2*margin+float(prob['joint_upper'][j]-prob['joint_lower'][j])+r['upper']-r['lower']
            row=dict(fixture=f,action=I,draws=768,full_lower=float(prob['joint_lower'][j]),full_upper=float(prob['joint_upper'][j]),full_MCSE=float(prob['mcse'][j]),RB_lower=r['lower'],RB_upper=r['upper'],RB_MCSE=r['mcse'],analytic_content_upper=analytic['probability'],independent_mean_difference=difference,Hoeffding_difference_bound=2*margin,agreement=ok,fit_CPU_seconds=fitcpu,full_q_CPU_seconds=qcpu,RB_CPU_seconds=cost,exact_lower_count_parity=exact_lower_parity,exact_upper_count_parity=exact_upper_parity,coarse_fine_event_enclosure=containment,exact_event_rows=768*len(actions),RB_approval_qualified=False,residual_union_risk=prob['truncation_risk']+r.get('truncation_risk',0))
            rows.append(row);write_json(out/f'{f}-RB{j}.json',r)
        if len(x)==500:
            start=time.process_time();check=sample(x,768,t+100,domain);dec=common_decision(x,full,check);elapsed=time.process_time()-start
            decisions.append(dict(fixture=f,full_check_and_menu_CPU_seconds=elapsed,posterior_approved=dec['posterior_approved'],fallback=dec['fallback'],attempts=dec['attempts'],interval=dec['interval'],search_bank_seed=s,check_bank_seed=t+100));write_json(out/f'{f}-decision.json',dec)
        print(f,flush=True)
    # Exact binomial finite-look coverage bound at the null, including all looks
    # and attempts, plus independently simulated power with fixed seed.
    d=c['decision'];alpha=d['acceptance_alpha']/(2*4);risk=[];g=generator(c['seeds']['risk']);B=6144;N=4096
    for p in [.95,.97,.99]:
        cumulative=np.zeros(N,int);previous=0;accepted=np.zeros(N,bool)
        per=[]
        for n in d['looks']:
            cumulative+=g.binomial(n-previous,p,size=N);previous=n
            k=next((k for k in range(n+1) if binom.sf(k-1,n,.95)<=alpha),n+1)
            accepted|=cumulative>=k;per.append(dict(B=n,minimum_successes=k,exact_null_tail=float(binom.sf(k-1,n,.95))))
        risk.append(dict(true_q=p,replicates=N,accepted=int(accepted.sum()),power=float(accepted.mean()),looks=per,simultaneous_null_bound=sum(r['exact_null_tail'] for r in per)*2+d['residual_risk_reserve']))
    import mpmath as mp
    mp.mp.dps=60
    for r in risk:
        for look in r['looks']:
            n=look['B'];k=look['minimum_successes'];p=mp.mpf('.95');term=mp.exp(mp.loggamma(n+1)-mp.loggamma(k+1)-mp.loggamma(n-k+1)+k*mp.log(p)+(n-k)*mp.log(1-p));total=term
            for j in range(k,n):term*=mp.mpf(n-j)/(j+1)*p/(1-p);total+=term
            look['null_tail_mp60']=str(total);look['float_tail_absolute_error']=abs(float(total)-look['exact_null_tail'])
    passed=all(r['agreement'] and r['coarse_fine_event_enclosure'] and r['exact_lower_count_parity'] and r['exact_upper_count_parity'] for r in rows) and risk[0]['simultaneous_null_bound']<=.02
    write_json(out/'summary.json',dict(passed=passed,reference_closed_qualified=passed,RB_approval_qualified=False,RB_reason='floating restricted moments/Beta SF have numerical checks but no outward-rounded analytic numerical certificate; diagnostic only',rows=rows,decisions=decisions,risk=risk,reference_minimum_successes=next(k for k in range(769) if 2*binom.sf(k-1,768,.95)+768e-8<=.02)))


def dpm_prior():
    from ..engines import Prior
    from ..priors import predictive_moment,prior_predictive
    out=output('dpm-prior');c=config()['dpm'];p=Prior(**{k:c[k] for k in Prior.__dataclass_fields__});rows=[]
    for domain in ['real','positive']:
        pred=prior_predictive(p,domain,64,20,config()['seeds']['dpm']);write_json(out/(domain+'-predictive.json'),pred)
        rows.append(dict(domain=domain,prior=pred['prior'],moments=pred['analytic_predictive_moments'],mean_range=[min(r['mu'] for r in pred['rows']),max(r['mu'] for r in pred['rows'])],SD_range=[min(r['sd'] for r in pred['rows']),max(r['sd'] for r in pred['rows'])],role='fixed external unit engineering prior; not scientifically elicited',fit_allowed=True))
    write_json(out/'summary.json',dict(rows=rows,route='ONE fixed-global stick; no replacement after failures'))


def dpm_fixture(label):
    from ..engines import Prior,dpm
    from ..diagnostics import assess
    out=output('dpm-'+label);c=config();dc=c['dpm'];p=Prior(**{k:dc[k] for k in Prior.__dataclass_fields__});json.loads((directory()/'dpm-prior/summary.json').read_text())
    f,domain,x=next(r for r in fixtures() if r[0]==label);seed=int(generator(c['seeds']['dpm'],len(x),int(domain=='positive')).bit_generator.random_raw());start=time.process_time()
    fit=dpm(x,1000,1000,4,20,seed,domain,p,diagnostic_state=True)
    np.savez_compressed(out/'parameters.npz',data=x,**{k:fit[k] for k in ['weights','location','variance','trace','sampler_states','allocation_counts']})
    # g is mathematically fixed at zero, not an unestimable stochastic state.
    state=np.concatenate([fit['trace'][...,:3],fit['sampler_states'][...,1:]],axis=2);names=['mu','sigma','CDF_data_median','occupied_components','empty_raw_second_share','occupied_max_variance','empty_weight'];gate=assess(state,names,out/'diagnostics')
    terminal=float(fit['weights'][...,-1].max());maxr=max(r['rhat'] or math.inf for r in gate['variables']);mine=min(min(r['ess_bulk'] or 0,r['ess_tail'] or 0) for r in gate['variables']);near=maxr<=1.03 and mine>=200
    rec=dict(fixture=f,seed=seed,prior=fit['metadata']['prior'],state_gate=gate,terminal_max=terminal,terminal_passed=terminal<=.001,maximum_Rhat=maxr,minimum_ESS=mine,extension_eligible=near,CPU_seconds=time.process_time()-start,qualified=False,full_targets='NOT RUN: state/terminal gates required',K40='NOT RUN: state/target gates required')
    # No automatic arbitrary extension. Defined near-gate cohorts need one
    # deterministic extension and full targets; dispatch explicitly if eligible.
    if gate['passed'] and terminal<=.001:rec['next_required']='full targets then K40; not qualified by state alone'
    write_json(out/'summary.json',rec);print({k:v for k,v in rec.items() if k!='state_gate'},flush=True)


def regression():
    import unittest
    from .. import tests as original,check_oracles
    from ..comp_validation import tests as cv1
    results=[]
    for label,module in [('original21',original),('cv1_21',cv1)]:
        r=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromModule(module));results.append(dict(label=label,run=r.testsRun,passed=r.wasSuccessful()))
    # check_oracles returns the independent rows, never fit a study.
    rows=check_oracles.run();write_json(directory()/'regression-oracles.json',rows)
    write_json(directory()/'regression-results.json',results)
    if not all(r['passed'] for r in results):raise RuntimeError('historical regression failed')


def examples():
    from .partition import conditional
    from .closed import ClosedBounds
    out=output('examples');rows=[]
    for domain,x in [('real',np.linspace(-2,2,20)),('positive',np.exp(np.linspace(-1,1,20)))]:
        ds=sample(x,4,config()['seeds']['identity']+9,domain);r=IntegerSweep(ds[0]).path([0,.1,math.inf]);shift=IntegerSweep(ds[0]).fixed_shift(0.);p=content(x,float(x[0]),float(x[-1]),base=prior_spec(domain)[1]);rows.append(dict(domain=domain,path=r,absolute_path=IntegerSweep(ds[0]).path([0,.1,math.inf],absolute=True),fixed_shift=shift,analytic_content=p,closed_event_bounds=ClosedBounds(ds[0]).event(float(x[0]),float(x[-1]))))
    write_json(out/'results.json',encode(rows));seal(out,dict(examples_run=True))


def dispatch(stage):
    if stage.startswith('dpm-') and stage not in ('dpm-prior','dpm-extension','dpm-targets'):return dpm_fixture(stage[4:])
    funcs={'report':__import__(__package__+'.publication',fromlist=['collect']).collect,'archive':__import__(__package__+'.publication',fromlist=['archive']).archive,'frozen-build':__import__(__package__+'.frozen',fromlist=['build']).build,'dpm-extension':dpm_extension,'dpm-targets':dpm_targets,'pilot-operational':__import__(__package__+'.pilot',fromlist=['run']).run,'full-bb':full_bb,'identity-secondary':identity_secondary,'current-parity':current_parity,'exact':exact,'identities':identities,'refinement':refinement,'priors':priors,'q':q,'dpm-prior':dpm_prior,'regression':regression,'examples':examples}
    if stage not in funcs:raise RuntimeError('stage unavailable; fail closed')
    return funcs[stage]()


def full_bb():
    out=output('full-bb');rows=[]
    for fi,(f,domain,x) in enumerate([list(fixtures())[i] for i in [1,3]]):
        seed=int(generator(config()['seeds']['refinement'],fi*2+1).bit_generator.random_raw());start=time.process_time();ds=sample(x,1000,seed,domain,model='BB');fit=time.process_time()-start
        save_fit({'draws':ds},out/f);start=time.perf_counter();cpu=time.process_time();a,t=arrays(ds);np.savez_compressed(out/(f+'-paths.npz'),values=a,ties=t)
        rows.append(dict(fixture=f,draws=1000,solves=13000,fit_CPU_seconds=fit,extraction_CPU_seconds=time.process_time()-cpu,extraction_wall_seconds=time.perf_counter()-start,backend='integer'))
        from ..native import build as old_build
        from ..functional import path as old_path
        old_build();start=time.perf_counter();cpu=time.process_time();old=old_path(ds[:64],config()['etas']);used=time.process_time()-cpu
        olda=np.array([[v[k] for k in FIELDS[:4]] for v in old]).reshape(64,12,4)
        rows.append(dict(fixture=f,draws=64,solves=832,backend='frozen weighted old ordering;separate baseline',extraction_CPU_seconds=used,extraction_wall_seconds=time.perf_counter()-start,maximum_scaled_objective_difference=float(np.max(abs(olda[:,:,2:4]-a[:64,:12,2:4]))/np.std(x)),endpoint_changed_rows=int(np.sum(np.max(abs(olda[:,:,:2]-a[:64,:12,:2]),axis=2)>1e-6*np.std(x))),same_exact_support_policy=False))
    write_json(out/'rows.json',rows)


def identity_secondary():
    from .dp import group_draw
    out=output('identity-secondary');rows=[];B=4096;delta=.001/100;pad=math.sqrt(math.log(2/delta)/(2*B))
    for fi,(domain,x,alpha) in enumerate([('real',np.repeat([-1.,0.,2.],7),1),('positive',np.linspace(.1,3,500),1),('real',np.repeat([-1.,0.,2.],7),.25),('positive',np.linspace(.1,3,500),4)]):
        base=prior_spec(domain)[1];ds=sample(x,B,config()['seeds']['identity']+10+fi,domain,concentration=alpha);I=[0,1];J=[1,3];s=content(x,*I,alpha=alpha,base=base);t=content(x,*J,alpha=alpha,base=base);inter=content(x,1,1,alpha=alpha,base=base)['mean'];A=len(x)+alpha
        p=np.array([d.interval_raw(*I,0) for d in ds]);q=np.array([d.interval_raw(*J,0) for d in ds]);expected_cross=s['mean']*t['mean']+(inter-s['mean']*t['mean'])/(A+1)
        np.savez_compressed(out/f'fixture-{fi}.npz',data=x,p=p,q=q)
        for name,values,expected in [('p²',p*p,s['variance']+s['mean']**2),('q²',q*q,t['variance']+t['mean']**2),('pq',p*q,expected_cross)]:
            error=abs(float(values.mean())-expected);rows.append(dict(domain=domain,n=len(x),alpha=alpha,target=name,draws=B,estimate=float(values.mean()),analytic=expected,absolute_error=error,bound=pad,passed=error<=pad+1e-10,kind='bounded simultaneous Hoeffding; overlap includes endpoint atoms'))
    write_json(out/'rows.json',rows);write_json(out/'summary.json',dict(passed=all(r['passed'] for r in rows),allocated_tests=100,family_alpha=.001,note='12 additional bounded tests; with primary phase88 individual inequalities total100 at .001/100 each'))


def current_parity():
    out=output('current-parity');rows=[]
    for model in ['BB','DP']:
        for tier in (['coarse','fine'] if model=='DP' else ['coarse']):
            p=inputs()/('engineering-rehearsal-release/'+model+('/refinement' if tier=='fine' else '')+'/draws.npz');bank=dict(np.load(p));saved=np.load(directory()/f'exact/{model}-{tier}.npz')['values'];ds=[restore(bank,j,model) for j in range(1000)];a,t=arrays(ds)
            rows.append(dict(model=model,tier=tier,draws=1000,fields=FIELDS,bitwise_targets_equal=bool(np.array_equal(a,saved)),source_fit_sha256=sha(p)))
    from ..functional import path as old_path
    critical=read_critical=__import__('json').loads((inputs()/'cv1/ties/legacy-refinement.json').read_text());worst=max(critical,key=lambda r:max(r['L'],r['U']));j=worst['draw_id'];base=inputs()/'engineering-rehearsal-release/DP';a=restore(dict(np.load(base/'draws.npz')),j);b=restore(dict(np.load(base/'refinement/draws.npz')),j);ra=old_path([a],config()['etas']);rb=old_path([b],config()['etas']);new={k:max(abs(x[k]-y[k]) for x,y in zip(ra,rb))/a.sigma for k in ['L','U','width','price']}
    write_json(out/'legacy-critical-replay.json',dict(draw_id=j,archive_row=worst,current_scaled_changes=new,bitwise_metrics_equal=all(new[k]==worst[k] for k in new)))
    write_json(out/'rows.json',rows)
    if not all(r['bitwise_targets_equal'] for r in rows):raise RuntimeError('current exact finite-law replay differs')


def dpm_extension():
    """Only the prespecified near-gate extension; same model and RNG prefix."""
    from ..engines import Prior,dpm
    from ..diagnostics import assess
    out=output('dpm-extension');c=config();dc=c['dpm'];p=Prior(**{k:dc[k] for k in Prior.__dataclass_fields__});rows=[]
    for f,domain,x in list(fixtures())[:4]:
        initial=json.loads((directory()/f'dpm-{f}/summary.json').read_text())
        if not initial['extension_eligible']:
            rows.append(dict(fixture=f,status='NOT RUN',reason='outside prospective near-gate Rhat/ESS rule'));continue
        dest=out/f;dest.mkdir();old=dict(np.load(directory()/f'dpm-{f}/parameters.npz'));state0=np.concatenate([old['trace'][...,:3],old['sampler_states'][...,1:]],axis=2)
        spread=np.ptp(state0.mean(axis=1),axis=0)/np.maximum(state0.std(axis=(0,1)),1e-100)
        if np.max(spread)>.5:
            rows.append(dict(fixture=f,status='NOT RUN',reason='serious between-chain separation',maximum_standardized_chain_mean_spread=float(np.max(spread))));continue
        start=time.process_time();fit=dpm(x,2000,1000,4,20,initial['seed'],domain,p,diagnostic_state=True)
        prefix=all(np.array_equal(fit[k][:,:1000],old[k]) for k in ['weights','location','variance','trace','sampler_states','allocation_counts'])
        if not prefix:raise RuntimeError('extension RNG prefix changed')
        np.savez_compressed(dest/'parameters.npz',data=x,**{k:fit[k] for k in ['weights','location','variance','trace','sampler_states','allocation_counts']})
        names=['mu','sigma','CDF_data_median','occupied_components','empty_raw_second_share','occupied_max_variance','empty_weight'];state=np.concatenate([fit['trace'][...,:3],fit['sampler_states'][...,1:]],axis=2);gate=assess(state,names,dest/'diagnostics');terminal=float(fit['weights'][...,-1].max())
        row=dict(fixture=f,status='completed_single_extension',seed=initial['seed'],draws_per_chain=2000,chains=4,prefix_bitwise_equal=prefix,state_gate=gate,terminal_max=terminal,terminal_passed=terminal<=.001,state_terminal_passed=gate['passed'] and terminal<=.001,CPU_seconds=time.process_time()-start,maximum_standardized_chain_mean_spread=float(np.max(spread)),further_extension_allowed=False,qualified=False)
        write_json(dest/'summary.json',row);rows.append(row);print({k:v for k,v in row.items() if k!='state_gate'},flush=True)
    write_json(out/'summary.json',rows)


def dpm_targets():
    from ..comp_validation.native import build,path
    from ..comp_validation.runner import draw
    from ..comp_validation.proofs import assess_targets
    from ..decisions import observed_menu,joint_probability
    from ..diagnostics import assess
    out=output('dpm-targets');rows=[];etas=config()['etas'];build()
    extended=json.loads((directory()/'dpm-extension/summary.json').read_text())
    for f,domain,x in list(fixtures())[:4]:
        ex=next(r for r in extended if r['fixture']==f);initial=json.loads((directory()/f'dpm-{f}/summary.json').read_text());base=directory()/f'dpm-{f}';passed=initial['state_gate']['passed'] and initial['terminal_passed']
        if ex.get('status')=='completed_single_extension':base=directory()/'dpm-extension'/f;passed=ex['state_terminal_passed']
        if not passed:rows.append(dict(fixture=f,status='NOT RUN',reason='state/terminal gate failed; no K40 or scientific fit'));continue
        z=dict(np.load(base/'parameters.npz'));C,B,K=z['weights'].shape;dest=out/f;dest.mkdir();values=[];errors=[];start=time.process_time();populations=[]
        for j in range(C*B):
            d=draw(z,j,domain);populations.append(d)
            try:r=path(d,etas);values.append([[v[k] for k in ['L','U','width','displacement','price']] for v in r])
            except (ArithmeticError,ValueError) as e:errors.append(dict(draw=j,error=repr(e)));values.append(np.full((12,5),np.nan))
        a=np.array(values);np.savez_compressed(dest/'paths.npz',values=a,fields=['L','U','W','delta','Price']);write_json(dest/'errors.json',errors)
        if errors:rows.append(dict(fixture=f,status='FAIL numerical full targets',failed_draws=len(errors),attempted=C*B,qualified=False));continue
        names=['mu','sigma','CDF_data_median'];columns=[z['trace'][...,:3].reshape(-1,3)]
        for k,eta in enumerate(etas):columns.append(a[:,k,:]);names += [f'{v}_eta{eta}' for v in ['L','U','W','delta','Price']]
        for k,eta in enumerate(etas):columns.append((a[:,k,3]/z['trace'][...,1].ravel())[:,None]);names.append(f'tilt_eta{eta}')
        tail=np.array([[d.survival(10.),d.interval_raw(10.,math.inf,1),*d.quantile([.99,.999])] for d in populations]);columns.append(tail);names+=['tail_mass10','tail_first10_stable','Q99','Q999']
        gate=assess_targets(np.concatenate(columns,axis=1).reshape(C,B,-1),names,dest/'diagnostics',includes_functionals=True)
        menu=observed_menu(x);actions=menu[[0,len(menu)//2,-1]];q=joint_probability(populations,actions,chains=C);qv=np.array([((d.closed_interval_stats(actions[:,0],actions[:,1])['mass']>=.9)&(abs(d.closed_interval_stats(actions[:,0],actions[:,1])['displacement'])<=.1*d.sigma)).astype(float) for d in populations]);qgate=assess(qv.reshape(C,B,3),['joint0','joint1','joint2'],dest/'q-diagnostics');qpass=qgate['passed'] and bool(np.all(q['mcse']<=.002)) and bool(np.all((q['joint_lower']>0)&(q['joint_upper']<1)))
        record=dict(fixture=f,status='completed targets',draws=C*B,functional_gate=gate,q_gate=qgate,q_values=q['joint_lower'].tolist(),q_MCSE=q['mcse'].tolist(),q_passed=qpass,qualified=False,CPU_seconds=time.process_time()-start,K40='NOT RUN: target qualification required')
        if gate['passed'] and qpass:raise RuntimeError('state and full targets passed: K40 comparison now required before qualification')
        write_json(dest/'summary.json',record);rows.append(record)
    write_json(out/'summary.json',rows)
