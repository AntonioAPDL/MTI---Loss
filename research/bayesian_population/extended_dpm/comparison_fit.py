"""Data-only prospective comparison fitter. No DGP/truth module imports.

The execution wrapper supplies only an observation file, support, locked model
controls and opaque seeds. Scoring is in a separate module after sealing.
"""
import hashlib,json,os,subprocess,time
from pathlib import Path
from dataclasses import asdict
import numpy as np
import pandas as pd
from .core import Collapsed,Blocked,prior
from .worker import ROOT,OUT,POP_NAMES,MODEL_NAMES,pack,unpack,summaries
from ..engines import generator
from ..storage import write_json,canonical,sha,seal,verify
from ..diagnostics import assess
from ..comp_validation.native import path
from ..comp_validation.portable import encode
from ..decisions import observed_menu,batch_mcse,common_decision
from .closed_decision import bounds


def sources():
    names=['core.py','fast.py','allocation.cpp','worker.py','moments.py','numerics.py','closed_decision.py','comparison_fit.py','diagnostic_units.R','quantile_mcse.R']
    return {n:sha(Path(__file__).with_name(n)) for n in names}


def load_chain(dest,B):
    blocks=[];metadata=[]
    for p in sorted(dest.glob('chunk-*/manifest.json')):
        if not p.parent.name[6:].isdigit():continue
        verify(p.parent);z=dict(np.load(p.parent/'parameters.npz'))
        if len(z['draw_ids']):blocks.append(z);metadata+=json.loads((p.parent/'metadata.json').read_text())
    K=max(z['weights'].shape[1] for z in blocks)
    for z in blocks:
        for key,fill in [('weights',0),('location',0),('variance',1)]:z[key]=np.pad(z[key],((0,0),(0,K-z[key].shape[1])),constant_values=fill)
    z={k:np.concatenate([b[k] for b in blocks]) for k in blocks[0]}
    if not np.array_equal(z['draw_ids'],np.arange(B)):raise RuntimeError('incomplete/duplicate case chain')
    return z,metadata


def chain(x,domain,p,sampler,K,B,warmup,seed,reconstruction_seed,chain_id,dest):
    dest.mkdir(parents=True,exist_ok=True)
    identity=dict(data_sha256=hashlib.sha256(x.tobytes()).hexdigest(),domain=domain,prior=asdict(p),sampler=sampler,K=K,retained=B,warmup=warmup,seed=int(seed),reconstruction_seed=int(reconstruction_seed),chain=chain_id,sources=sources())
    write_json(dest/'identity.json',identity);cls=Blocked if sampler=='blocked' else Collapsed
    kw={'K':K} if cls is Blocked else {'splitmerge':sampler=='splitmerge','native':True}
    s=cls(x,domain,p,seed,chain_id,**kw);iteration=0
    chunks=sorted(p for p in dest.glob('chunk-*/state.json') if p.parent.name[6:].isdigit())
    if chunks:
        state=json.loads(chunks[-1].read_text());s.restore(state['state']);iteration=state['iteration']
    thresholds=np.quantile(x,[.1,.5,.9,.95])
    while iteration<warmup+B:
        stop=min(warmup+B,iteration+250);d=dest/f'chunk-{stop:06d}';part=d.with_name(d.name+'.working')
        if part.exists():
            q=dest.parent/'quarantine';q.mkdir(exist_ok=True);i=0
            while (q/f'{dest.name}-{part.name}-{i}').exists():i+=1
            part.rename(q/f'{dest.name}-{part.name}-{i}')
        part.mkdir();draws=[];values=[];metadata=[];ids=[]
        for it in range(iteration,stop):
            draw=None
            try:
                s.step()
                if it>=warmup:
                    draw,state=s.population(reconstruction_seed,it-warmup);draws.append(draw);values.append(summaries(draw,state,thresholds));metadata.append(dict(population=draw.metadata,state=state));ids.append(it-warmup)
            except (ArithmeticError,ValueError) as exc:
                write_json(part/'failure.json',dict(iteration=it,state=s.state(),error=repr(exc)))
                if draw is not None:np.savez_compressed(part/'failed-population.npz',**pack([draw]))
                raise
        np.savez_compressed(part/'parameters.npz',**pack(draws),values=np.asarray(values).reshape(-1,len(POP_NAMES+MODEL_NAMES)),draw_ids=np.asarray(ids,int))
        write_json(part/'metadata.json',metadata);write_json(part/'state.json',dict(iteration=stop,state=s.state()));seal(part,dict(identity_sha256=sha(dest/'identity.json'),iteration_start=iteration,iteration_stop=stop));os.rename(part,d);iteration=stop
    return load_chain(dest,B)


def rank(values,names,dest):
    raw=assess(values,names,dest/'raw',includes_functionals=True)
    subprocess.run(['Rscript',str(Path(__file__).with_name('diagnostic_units.R')),str(dest/'raw/diagnostic_input.csv'),str(dest/'unit.csv')],check=True,capture_output=True,text=True)
    dd=pd.read_csv(dest/'unit.csv');variables=dd.astype(object).where(pd.notna(dd),None).to_dict('records')
    passed=bool(np.isfinite(dd[['rhat','ess_bulk','ess_tail','mcse_mean']]).all().all() and (dd.rhat<=1.01).all() and (dd.ess_bulk>=400).all() and (dd.ess_tail>=400).all())
    return dict(passed=passed,variables=variables,raw=raw)


def population_gate(parts,p,sd,dest):
    names=POP_NAMES+MODEL_NAMES;keep=[i for i,n in enumerate(names) if n!='g' or p.global_sd>0];a=np.stack([z['values'][:,keep] for z,m in parts]);gate=rank(a,[names[i] for i in keep],dest)
    limits={n:.01*sd for n in ['mu','sigma','Q05','Q50','Q95','tail_first']};limits.update(tail_second=.01*sd*sd)
    limits.update({n:.005 for n in ['CDF_q10','CDF_q50','CDF_q90','density_median','tail_mass']})
    precise=all(r['mcse_mean'] is not None and r['mcse_mean']<=limits[r['variable']] for r in gate['variables'] if r['variable'] in limits)
    terminal=max(float(z['values'][:,-1].max()) for z,m in parts)
    return dict(passed=gate['passed'] and precise and terminal<=.001,rank=gate,precision_passed=precise,terminal_max=terminal)


def bank(x,domain,controls,seed,dest):
    p=prior(controls['prior'],domain);parts=[]
    for c in range(4):
        recon=int(generator(seed,c,110).bit_generator.random_raw());parts.append(chain(x,domain,p,controls['sampler'],controls['K'],controls['retained'],2000,seed,recon,c,dest/f'chain{c}'))
    gate=population_gate(parts,p,float(np.std(x,ddof=1)),dest/'diagnostics');write_json(dest/'gate.json',gate);return parts,gate


def probabilities(parts,domain,p,I,limit=None):
    lower=[];upper=[]
    for z,meta in parts:
        N=len(z['draw_ids']) if limit is None else min(limit,len(z['draw_ids']));a=[];b=[]
        for i in range(N):
            lo,hi=bounds(unpack(z,i,domain,p,meta[i]['population']),I);a.append(lo);b.append(hi)
        lower.append(a);upper.append(b)
    return np.asarray(lower,bool),np.asarray(upper,bool)


def replay_pair(x,domain,p,controls,seed,chain_dest,c,i):
    identity=json.loads((chain_dest/'identity.json').read_text());cls=Blocked if controls['sampler']=='blocked' else Collapsed
    kw={'K':controls['K']} if cls is Blocked else {'splitmerge':controls['sampler']=='splitmerge','native':True}
    s=cls(x,domain,p,seed,c,**kw);wanted=2000+int(i)+1
    states=[q for q in chain_dest.glob('chunk-*/state.json') if q.parent.name[6:].isdigit() and int(q.parent.name[6:])<wanted]
    previous=max(states,key=lambda q:int(q.parent.name[6:])) if states else None;iteration=0
    if previous:
        state=json.loads(previous.read_text());s.restore(state['state']);iteration=state['iteration']
    while iteration<wanted:s.step();iteration+=1
    return s.population(identity['reconstruction_seed'],int(i))[0],s.population(identity['reconstruction_seed'],int(i),True)[0]


def endpoint_resolution(values,x):
    a=np.asarray(values).reshape(-1,9);sd=float(np.std(x,ddof=1));result={}
    for k,name in [(0,'L'),(1,'U')]:
        v=a[:,k];indices=np.searchsorted(x,v);distance=np.minimum(abs(v-x[np.clip(indices,0,len(x)-1)]),abs(v-x[np.clip(indices-1,0,len(x)-1)]))
        result[name+'_unique_fraction']=len(np.unique(v))/len(v);result[name+'_near_observation_fraction']=float(np.mean(distance<=1e-10*sd))
    return dict(result,scope='descriptive stored-draw resolution only; not a stability or UQ certificate')


def functionals(parts,domain,p,sd,dest,refined_population,observations):
    dest.mkdir(exist_ok=True);arrays=[];errors=[];bound_arrays=[];start=time.process_time()
    for c,(z,meta) in enumerate(parts):
        rows=[];bounds0=[];refine_ids=set(map(int,np.linspace(0,len(z['draw_ids'])-1,16,dtype=int)))
        for i in range(len(z['draw_ids'])):
            if time.process_time()-start>=1800:
                remaining=len(z['draw_ids'])-i;rows.extend([[float('nan')]*9 for _ in range(remaining)]);bounds0.extend([float('nan')]*remaining);errors.append(dict(chain=c,draw=i,error='prospective1800CPU-second functional extraction resource gate',not_run=remaining));break
            d=unpack(z,i,domain,p,meta[i]['population'])
            try:
                r=path(d,[.1])[0]
                if r['status']!='numerical_gap_met':raise ArithmeticError(r['status'])
                rows.append([r['L'],r['U'],r['width'],r['displacement']/d.sigma,r['price'],r['free_L'],r['free_U'],r['free_width'],r['free_displacement']/d.sigma]);bounds0.append(r['price_error_bound'])
                if i in refine_ids:
                    coarse,fine=refined_population(c,i)
                    if not (np.array_equal(coarse.weights,d.weights) and np.array_equal(coarse.loc,d.loc) and np.array_equal(coarse.variance,d.variance)):raise ArithmeticError('functional saved/replayed population differs')
                    tight=path(fine,[.1],relative_gap=1e-8)[0]
                    if tight['status']!='numerical_gap_met' or max(abs(r[k]-tight[k])/sd for k in ['L','U','width','price'])>1e-6:errors.append(dict(chain=c,draw=i,error='100x numerical refinement unresolved'))
            except (ArithmeticError,ValueError) as e:
                if len(rows)<=i:rows.append([float('nan')]*9);bounds0.append(float('nan'))
                errors.append(dict(chain=c,draw=i,error=repr(e)))
        arrays.append(rows);bound_arrays.append(bounds0)
    a=np.asarray(arrays);bb=np.asarray(bound_arrays);np.savez_compressed(dest/'values.npz',values=a,price_error_bound=bb);write_json(dest/'errors.json',errors)
    names=['L','U','width','tilt','price','free_L','free_U','free_width','free_tilt'];gate=None;quantile=[];result=dict(available=False,qualified=False,errors=len(errors))
    if not errors:
        gate=rank(a,names,dest/'rank');precise=all(r['mcse_mean'] is not None and r['mcse_mean']<=.01*(1 if r['variable'] in ['tilt','free_tilt'] else sd) for r in gate['variables'])
        subprocess.run(['Rscript',str(Path(__file__).with_name('quantile_mcse.R')),str(dest/'rank/raw/diagnostic_input.csv'),str(dest/'quantile_mcse.csv')],check=True,capture_output=True,text=True)
        q=pd.read_csv(dest/'quantile_mcse.csv');credible=bool(np.isfinite(q.mcse).all() and all(3.92*r.mcse<=.1*(1 if r.variable in ['tilt','free_tilt'] else sd) for r in q.itertuples()))
        positive=np.sum(a[:,:,4]-bb>0,axis=1).astype(int).tolist();quantile=np.quantile(a.reshape(-1,9),[.025,.5,.975],axis=0).tolist()
        result.update(available=True,qualified=bool(gate['passed'] and precise and credible and all(n>0 for n in positive)),rank=gate,mean_precision=precise,credible_precision=credible,positive_price_counts=positive,quantiles=quantile,fields=names,mean=np.mean(a,axis=(0,1)).tolist(),endpoint_resolution=endpoint_resolution(a,observations))
    write_json(dest/'summary.json',result);return result


def refine_check(x,domain,p,controls,seed,dest,I):
    records=[]
    for c in range(4):
        chain_dest=dest/f'chain{c}';identity=json.loads((chain_dest/'identity.json').read_text());z,meta=load_chain(chain_dest,controls['retained']);cls=Blocked if controls['sampler']=='blocked' else Collapsed
        kw={'K':controls['K']} if cls is Blocked else {'splitmerge':controls['sampler']=='splitmerge','native':True}
        for i in np.linspace(0,controls['retained']-1,16,dtype=int):
            s=cls(x,domain,p,seed,c,**kw);wanted=2000+int(i)+1
            states=[p0 for p0 in chain_dest.glob('chunk-*/state.json') if p0.parent.name[6:].isdigit() and int(p0.parent.name[6:])<wanted]
            previous=max(states,key=lambda p0:int(p0.parent.name[6:])) if states else None;iteration=0
            if previous:
                state=json.loads(previous.read_text());s.restore(state['state']);iteration=state['iteration']
            while iteration<wanted:s.step();iteration+=1
            coarse,_=s.population(identity['reconstruction_seed'],int(i));fine,_=s.population(identity['reconstruction_seed'],int(i),True);saved=unpack(z,int(i),domain,p,meta[int(i)]['population'])
            parity=np.array_equal(coarse.weights,saved.weights) and np.array_equal(coarse.loc,saved.loc) and np.array_equal(coarse.variance,saved.variance)
            lo,hi=bounds(coarse,I);fl,fh=bounds(fine,I);compatible=bool(np.all(~lo|fh) and np.all(~fl|hi));records.append(dict(chain=c,draw=int(i),replay_parity=bool(parity),enclosures_compatible=compatible))
            d=dest/f'refinement-{c}-{i}';d.mkdir();np.savez_compressed(d/'coarse.npz',**pack([coarse]));np.savez_compressed(d/'fine.npz',**pack([fine]))
    write_json(dest/'refinement.json',records);return all(r['replay_parity'] and r['enclosures_compatible'] for r in records)


def dpm_predict(x,domain,controls,seeds,dest):
    p=prior(controls['prior'],domain);dest.mkdir(exist_ok=True);start=time.process_time();parts,gate=bank(x,domain,controls,int(seeds['dpm_search']),dest/'search')
    result=dict(model='DPM',available=True,interval_applicable=bool(controls['decision_qualified']),posterior_approved=False,fallback=bool(controls['decision_qualified']),interval=x[[0,-1]].tolist() if controls['decision_qualified'] else None,status='unqualified_search_posterior',search_gate=gate,functional=dict(available=False,qualified=False,reason='population gate failed'),scope='decision research' if controls['decision_qualified'] else 'functional research only')
    means={r['variable']:r['mean'] for r in gate['rank']['variables']};q=np.quantile(x,[.1,.5,.9]);empirical=np.searchsorted(x,q,side='right')/len(x);posterior=np.array([means[k] for k in ['CDF_q10','CDF_q50','CDF_q90']])
    result['adequacy']=dict(posterior_predictive_CDF=posterior.tolist(),empirical_CDF=empirical.tolist(),maximum_CDF_discrepancy=float(max(abs(posterior-empirical))),scope='descriptive in-sample three-quantile check; not a model adequacy test; inspect population qualification separately')
    if gate['passed']:
        try:f=functionals(parts,domain,p,float(np.std(x,ddof=1)),dest/'functional',lambda c,i:replay_pair(x,domain,p,controls,int(seeds['dpm_search']),dest/'search'/f'chain{c}',c,i),x)
        except (ArithmeticError,ValueError) as exc:f=dict(available=False,qualified=False,error=repr(exc),scope='functional numerical failure; decision target evaluated separately')
        f['case_gate_passed']=bool(f['qualified']);f['qualified']=bool(f['qualified'] and controls['functional_qualified']);result['functional']=f
        if not controls['decision_qualified']:result['status']='functional_only'
        if controls['decision_qualified']:
            menu=observed_menu(x,int(np.ceil(.934*len(x))));lower,upper=probabilities(parts,domain,p,menu,1024);q=lower.mean(axis=(0,1));indices=[]
            for threshold in [.99,.997]:
                eligible=np.flatnonzero(q>=threshold)
                if len(eligible) and int(eligible[0]) not in indices:indices.append(int(eligible[0]))
            write_json(dest/'selection-before-check.json',dict(menu=menu.tolist(),search_q=q.tolist(),candidates=indices))
            result['status']='no_search_candidate'
            if indices:
                checked,cgate=bank(x,domain,controls,int(seeds['dpm_check']),dest/'check');result['check_gate']=cgate;consistent=False
                if cgate['passed']:
                    old={r['variable']:r for r in gate['rank']['variables']};consistent=True;comparisons=[];sd=float(np.std(x,ddof=1))
                    for r in cgate['rank']['variables']:
                        name=r['variable'];scale=sd*sd if name=='tail_second' else sd if name in ['mu','sigma','Q05','Q50','Q95','tail_first'] else 1.
                        limit=.01*scale+3*np.hypot(r['mcse_mean'],old[name]['mcse_mean']);ok=abs(r['mean']-old[name]['mean'])<=limit;consistent=consistent and ok;comparisons.append(dict(variable=name,passed=bool(ok),difference=abs(r['mean']-old[name]['mean']),limit=float(limit)))
                    result['bank_consistency']=comparisons
                if cgate['passed'] and consistent:
                    refined=refine_check(x,domain,p,controls,int(seeds['dpm_check']),dest/'check',menu[indices]);result['refinement_passed']=refined
                    a,b=probabilities(checked,domain,p,menu[indices]);np.savez_compressed(dest/'check-indicators.npz',lower=a,upper=b)
                    dg=assess(a.astype(float),[f'candidate{i}' for i in indices],dest/'probability',includes_functionals=True);bs=batch_mcse(a.reshape(-1,len(indices)).astype(float),4);attempts=[]
                    for k,(idx,r) in enumerate(zip(indices,dg['variables'])):
                        q0=float(a[:,:,k].mean());mcse=max(float(bs[k]),r['mcse_mean'] or 0);variable=0<q0<1;ess=min(a.shape[0]*a.shape[1],q0*(1-q0)/(mcse*mcse)) if variable and mcse>0 else 0
                        reliable=bool(refined and variable and r['rhat'] is not None and r['rhat']<=1.01 and r['ess_bulk'] is not None and r['ess_bulk']>=1000 and ess>=1000 and mcse<=.005 and q0-2.576*mcse>=.95)
                        attempts.append(dict(candidate=idx,q_lower=q0,q_upper=float(b[:,:,k].mean()),mcse=mcse,mean_ESS=ess,rank=r,approved=reliable))
                        if reliable and not result['posterior_approved']:result.update(posterior_approved=True,fallback=False,interval=menu[idx].tolist(),status='approximate_MCMC_approved')
                    result['attempts']=attempts
                    if not result['posterior_approved']:result['status']='unresolved_or_rejected_MCMC_probability'
                else:
                    result['status']='unqualified_or_inconsistent_check_bank';result['functional']['qualified']=False;result['functional']['scope']='descriptive only: independent check bank not qualified/consistent'
    result['CPU_seconds']=time.process_time()-start;write_json(dest/'prediction.json',encode(result));return result


def iid_predict(x,domain,seeds,dest):
    from ..population_validation_v2.dp import sample
    from ..population_validation_v2.weighted import IntegerSweep
    from ..population_validation_v2.closed import bank as exact_bank
    from scipy.stats import binom
    result=[]
    for model_index,model in enumerate(['BB','DP']):
        model_seeds={purpose:int(generator(int(seeds[purpose]),771,model_index).bit_generator.random_raw()) for purpose in ['iid_search','iid_check','iid_functional']}
        d=dest/model;d.mkdir(parents=True,exist_ok=True);start=time.process_time();a=sample(x,768,model_seeds['iid_search'],domain,model=model);b=sample(x,768,model_seeds['iid_check'],domain,model=model)
        decision=common_decision(x,a,b,count=int(np.ceil(.934*len(x))))
        if decision['posterior_approved']:
            proof=exact_bank(b,[decision['interval']]);minimum=next(k for k in range(769) if 2*binom.sf(k-1,768,.95)+proof['risk']<=.02)
            if int(proof['lower'].sum())<minimum:raise ArithmeticError('IID exact finite-input recheck failed')
            decision['exact_recheck']=dict(successes=int(proof['lower'].sum()),minimum=minimum,risk=proof['risk'])
        write_json(d/'decision.json',encode(decision));draws=sample(x,1000,model_seeds['iid_functional'],domain,model=model);rows=[]
        for draw in draws:
            eta,free=IntegerSweep(draw).path([.1,float('inf')]);rows.append([eta['L'],eta['U'],eta['width'],eta['displacement']/draw.sigma,eta['price'],free['L'],free['U'],free['width'],free['displacement']/draw.sigma])
        values=np.asarray(rows);np.savez_compressed(d/'functional.npz',values=values)
        q=np.quantile(x,[.1,.5,.9]);posterior=np.mean([draw.cdf(q) for draw in draws],axis=0);empirical=np.searchsorted(x,q,side='right')/len(x);adequacy=dict(posterior_predictive_CDF=posterior.tolist(),empirical_CDF=empirical.tolist(),maximum_CDF_discrepancy=float(max(abs(posterior-empirical))),scope='descriptive in-sample three-quantile check, not a model adequacy test')
        f=dict(available=True,qualified=False,scope='descriptive; previously unqualified full BB/DP optimizer UQ is not promoted',quantiles=np.quantile(values,[.025,.5,.975],axis=0).tolist(),mean=values.mean(axis=0).tolist(),fields=['L','U','width','tilt','price','free_L','free_U','free_width','free_tilt'],endpoint_resolution=endpoint_resolution(values,x))
        result.append(dict(model=model,available=True,interval=decision['interval'],posterior_approved=decision['posterior_approved'],fallback=decision['fallback'],status=decision['status'],functional=f,adequacy=adequacy,posterior_stream_seeds=model_seeds,CPU_seconds=time.process_time()-start))
    return result


def run(job):
    allowed={'kind','target_stage','key','data_file','domain','controls','seeds','destination','cpu_reserve','affinity'}
    if set(job)-allowed:raise ValueError('fit wrapper refuses scoring/generating metadata')
    x=np.asarray(np.load(job['data_file'],allow_pickle=False),float)
    if x.ndim!=1 or len(x) not in [100,500] or not np.isfinite(x).all():raise ValueError('registered finite observation sizes required')
    if job['domain'] not in ['real','positive'] or np.any(np.diff(x)<0) or (job['domain']=='positive' and np.any(x<=0)):raise ValueError('ordered observations in the declared support required')
    dest=Path(job['destination']);identity=dict(data_sha256=hashlib.sha256(x.tobytes()).hexdigest(),domain=job['domain'],controls=job['controls'],seeds=job['seeds'],sources=sources())
    if (dest/'manifest.json').exists():
        m=verify(dest)
        if m['metadata']['identity']!=identity:raise RuntimeError('stale case prediction')
        return json.loads((dest/'prediction.json').read_text())
    dest.mkdir(exist_ok=True,parents=True);write_json(dest/'identity.json',identity);np.save(dest/'data.npy',x,allow_pickle=False);rows=[]
    try:rows.append(dpm_predict(x,job['domain'],job['controls'],job['seeds'],dest/'DPM'))
    except (ArithmeticError,ValueError) as e:
        # Preserve partial chains and all logs; a failed scientific fit is a
        # scored unavailable model, never a silently rerun or omitted dataset.
        rows.append(dict(model='DPM',available=True,interval_applicable=bool(job['controls']['decision_qualified']),posterior_approved=False,fallback=bool(job['controls']['decision_qualified']),interval=x[[0,-1]].tolist() if job['controls']['decision_qualified'] else None,status='fit_or_numerical_failure',error=repr(e),functional=dict(available=False,qualified=False)))
    rows+=iid_predict(x,job['domain'],job['seeds'],dest/'IID')
    prediction=dict(identity=identity,models=rows,predictions_sealed_before_score=True);write_json(dest/'prediction.json',encode(prediction));seal(dest,dict(identity=identity,predictions_sealed_before_score=True));return prediction

