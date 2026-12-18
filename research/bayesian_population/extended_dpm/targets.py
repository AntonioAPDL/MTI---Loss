"""Gated MTI functional extraction from sealed chains; never fits new data."""
import json,subprocess,time
from pathlib import Path
import numpy as np
from .worker import OUT,config,load_chain,fixture,prior,unpack,seed_for
from .core import Collapsed,Blocked
from ..storage import write_json,sha,seal,verify
from ..comp_validation.native import path
from ..diagnostics import assess

NAMES=['L','U','width','tilt','price','free_L','free_U','free_width','free_tilt']


def values(r,d):
    return [r['L'],r['U'],r['width'],r['displacement']/d.sigma,r['price'],r['free_L'],r['free_U'],r['free_width'],r['free_displacement']/d.sigma]


def fine_draws(key,ids):
    """Replay only the necessary saved within-chunk transitions, same streams."""
    identity=json.loads((OUT/'chains'/key/'identity.json').read_text());j=identity['job'];x,domain,_=fixture(j['fixture']);p=prior(j['prior'],domain)
    cls=Blocked if j['sampler']=='blocked' else Collapsed
    kwargs={'K':j.get('K',20)} if cls is Blocked else {'splitmerge':j['sampler']=='splitmerge','native':True}
    sampler=cls(x,domain,p,identity['seed'],j['chain'],**kwargs)
    chunks=sorted((OUT/'chains'/key).glob('chunk-*/state.json'));warmup=config()['warmup'];output={}
    for draw_id in sorted(ids):
        wanted=warmup+int(draw_id)+1
        candidates=[p for p in chunks if int(p.parent.name.split('-')[1])<wanted]
        start=max(candidates,key=lambda p:int(p.parent.name.split('-')[1])) if candidates else None
        if start:
            state=json.loads(start.read_text());sampler.restore(state['state']);iteration=state['iteration']
        else:
            sampler=cls(x,domain,p,identity['seed'],j['chain'],**kwargs);iteration=0
        while iteration<wanted:sampler.step();iteration+=1
        s=seed_for('qualification',identity['seed'],j['chain'])
        output[int(draw_id)]=(sampler.population(s,int(draw_id))[0],sampler.population(s,int(draw_id),True)[0])
    return output


def run(job):
    if job.get('target_stage')=='scientific':
        from .comparison_fit import run as predict_case
        return predict_case(job)
    if job.get('target_stage')=='units':
        from .unit_diagnostics import repair
        return repair(job)
    if job.get('target_stage')=='closed':
        from .closed_decision import audit
        return audit(job)
    # Refuse extraction disguised as qualification of a failed state bank.
    state=json.loads((OUT/job.get('state_directory','diagnostics')/job['state_key']/'summary.json').read_text())
    if not state['passed']:raise RuntimeError('population/state gate blocks full target extraction')
    key=job['chain_key'];z,identity,metadata=load_chain(key,job['draws']);x,domain,_=fixture(job['fixture']);p=prior(job['prior'],domain)
    dest=OUT/'targets'/job['key'];dest.mkdir(parents=True,exist_ok=False);rows=[];numerical_bounds=[];errors=[];refinements=[];subset=[]
    B=job['draws'];subset_ids=set(map(int,np.linspace(0,B-1,32,dtype=int)));refine_ids=set(map(int,np.linspace(0,B-1,16,dtype=int)))
    fine={} if job['sampler']=='blocked' else fine_draws(key,refine_ids)
    for i in range(B):
        d=unpack(z,i,domain,p,metadata[i]['population'])
        try:
            r=path(d,[.1])[0]
            if r['status']!='numerical_gap_met':raise ArithmeticError(r['status'])
            v=values(r,d);rows.append(v);numerical_bounds.append([r['numerical_gap'],r['price_error_bound']])
            if i in subset_ids:
                rr=path(d,config()['etas']);subset.append(dict(draw=i,rows=rr))
                if any(a['status']!='numerical_gap_met' for a in rr):errors.append(dict(draw=i,scope='13-point subset',error='unresolved gap'))
            if i in refine_ids:
                dd=d
                parity=True
                if i in fine:
                    coarse,dd=fine[i];parity=(np.array_equal(coarse.weights,d.weights) and np.array_equal(coarse.loc,d.loc) and np.array_equal(coarse.variance,d.variance))
                    if not parity:raise ArithmeticError('saved/replayed population differs')
                tight=path(dd,[.1],relative_gap=1e-8)[0];vv=values(tight,dd)
                diff=abs(np.asarray(v)-vv);scale=np.full(len(v),np.std(x,ddof=1));scale[[3,8]]=1
                ok=tight['status']=='numerical_gap_met' and bool(np.all(diff[[0,1,2,4]]/scale[[0,1,2,4]]<=1e-6))
                refinements.append(dict(draw=i,replay_parity=parity,maximum_scaled_endpoint_width_price_difference=float(max(diff[[0,1,2,4]]/scale[[0,1,2,4]])),passed=ok,coarse_population_mu=d.mu,fine_population_mu=dd.mu,coarse_population_sd=d.sigma,fine_population_sd=dd.sigma))
        except (ArithmeticError,ValueError) as exc:
            if len(rows)<=i:rows.append([float('nan')]*len(NAMES));numerical_bounds.append([float('nan')]*2)
            errors.append(dict(draw=i,error=repr(exc)))
    np.savez_compressed(dest/'values.npz',values=np.asarray(rows),numerical_bounds=np.asarray(numerical_bounds),bound_names=np.array(['primary_gap','price_error_bound']),names=np.asarray(NAMES),draw_ids=z['draw_ids'])
    # Keep rich per-draw dictionaries with NumPy/infinity encoded consistently.
    from ..comp_validation.portable import encode
    write_json(dest/'subset.json',encode(subset));write_json(dest/'errors.json',errors);write_json(dest/'refinement.json',refinements)
    rec=dict(job=job,draws=B,numerical_failures=len(errors),numerical_passed=not errors,refinement_passed=len(refinements)==16 and all(r['passed'] for r in refinements),source_sha256=sha(Path(__file__)),chain_identity_sha256=sha(OUT/'chains'/key/'identity.json'),state_gate_sha256=sha(OUT/'diagnostics'/job['state_key']/'summary.json'))
    write_json(dest/'summary.json',rec);seal(dest,rec);return rec


def aggregate(group,keys,draws):
    dest=OUT/'target-diagnostics'/(group+f'-B{draws}');dest.mkdir(parents=True,exist_ok=False);summaries=[];arrays=[];bounds=[]
    for key in keys:
        d=OUT/'targets'/key;verify(d);summaries.append(json.loads((d/'summary.json').read_text()));z=np.load(d/'values.npz');arrays.append(z['values']);bounds.append(z['numerical_bounds'])
    job=summaries[0]['job'];x,_,_=fixture(job['fixture']);sd=float(np.std(x,ddof=1));a=np.stack(arrays)
    numeric=all(s['numerical_passed'] and s['refinement_passed'] for s in summaries)
    gate=None;raw_gate=None;precision=False;credible=False;quantile_rows=[];positive_counts=[0]*4
    if np.isfinite(a).all():
        raw_gate=assess(a,NAMES,dest/'rank',includes_functionals=True)
        subprocess.run(['Rscript',str(Path(__file__).with_name('diagnostic_units.R')),str(dest/'rank/diagnostic_input.csv'),str(dest/'unit_diagnostics.csv')],check=True,capture_output=True,text=True)
        import pandas as pd
        dd=pd.read_csv(dest/'unit_diagnostics.csv');variables=dd.astype(object).where(pd.notna(dd),None).to_dict('records')
        passed=bool(np.isfinite(dd[['rhat','ess_bulk','ess_tail','mcse_mean']]).all().all() and (dd.rhat<=1.01).all() and (dd.ess_bulk>=400).all() and (dd.ess_tail>=400).all())
        gate=dict(passed=passed,variables=variables,includes_functionals=True,scope='unit-invariant registered scalar diagnostics; original raw results retained')
        precision=all(r['mcse_mean'] is not None and r['mcse_mean']<=.01*(1 if r['variable'] in ['tilt','free_tilt'] else sd) for r in gate['variables'])
        subprocess.run(['Rscript',str(Path(__file__).with_name('quantile_mcse.R')),str(dest/'rank/diagnostic_input.csv'),str(dest/'quantile_mcse.csv')],check=True,capture_output=True,text=True)
        import pandas as pd
        q=pd.read_csv(dest/'quantile_mcse.csv');quantile_rows=q.astype(object).where(pd.notna(q),None).to_dict('records')
        credible=all(r['mcse'] is not None and 3.92*r['mcse']<=.1*(1 if r['variable'] in ['tilt','free_tilt'] else sd) for r in quantile_rows)
        positive_counts=np.sum(a[:,:,4]-np.stack(bounds)[:,:,1]>0,axis=1).astype(int).tolist()
    rare_price_resolved=all(n>0 for n in positive_counts)
    rec=dict(group=group,fixture=job['fixture'],prior=job['prior'],sampler=job['sampler'],draws=draws,chains=4,numerical_passed=numeric,raw_rank_gate=raw_gate,rank_gate=gate,mean_precision_passed=precision,credible_limit_precision_passed=credible,price_resolved_above_numerical_error_each_chain=rare_price_resolved,certified_positive_prices_per_chain=positive_counts,credible_limit_precision_scope='dependence-adjusted asymptotic MC uncertainty; not an IID order-statistic certificate',passed=bool(numeric and gate and gate['passed'] and precision and credible and rare_price_resolved),quantile_rows=quantile_rows)
    write_json(dest/'summary.json',rec);seal(dest,dict(group=group));return rec


if __name__=='__main__':
    import sys
    plan=json.loads(Path(sys.argv[1]).read_text());aggregate(**plan)
