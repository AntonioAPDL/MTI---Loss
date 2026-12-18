"""One independently bounded, state-qualified posterior-target cohort."""
import json,time
import numpy as np
from .resources import directory,config
from .blocks import schedule,run as blocks,aggregate
from .runner import draw
from ..storage import write_json,sha,verify
from ..diagnostics import assess
from .proofs import assess_targets,universal_zero_price
from ..decisions import observed_menu,joint_probability


def run(cohort):
    c=config();base=directory()/'collapsed';fits=json.loads((base/'results.json').read_text())
    selected=[r for r in fits if f"{r['law']}-{r['n']}-K{r['K']}"==cohort]
    if len(selected)!=1:raise ValueError('unregistered cohort')
    meta=selected[0]
    if not meta['state_terminal_passed']:raise RuntimeError('state/terminal gate failed; full target cohort blocked')
    out=directory()/'collapsed-targets'/cohort;out.mkdir(parents=True);p=base/cohort/'parameters.npz';z=dict(np.load(p));jobs=schedule(cohort,sha(p),4000,64)
    start=time.perf_counter();cpu=time.process_time()
    result=blocks(jobs,p,meta['domain'],out/'blocks',c['etas'],execute_requested=True)
    arrays=np.concatenate([np.load(path/'path.npz')['values'] for path in result['paths']]);statuses=np.concatenate([np.load(path/'path.npz')['status'] for path in result['paths']])
    np.savez_compressed(out/'targets.npz',values=arrays,statuses=statuses)
    names=['mu','sigma','CDF_data_median','global_location','occupied','empty_raw_second_share','occupied_max_variance','empty_weight']
    values=[np.concatenate([z['trace'][...,:3],z['sampler_states']],axis=2).reshape(4000,-1)]
    for i,eta in enumerate(c['etas']):
        values.append(arrays[:,i,:5]);names += [f'{name}_eta{eta}' for name in ['L','U','W','delta','Price']]
        values.append((arrays[:,i,3]/z['trace'][...,1].ravel())[:,None]);names.append(f'tilt_eta{eta}')
    values.append(arrays[:,0,8:9]);names.append('W_unconstrained')
    quality=assess_targets(np.concatenate(values,axis=1).reshape(4,1000,-1),names,out/'diagnostics',includes_functionals=True)
    numeric=bool(np.all(statuses=='numerical_gap_met'))
    flat_prices=[eta for i,eta in enumerate(c['etas']) if not universal_zero_price(.9,eta) and np.max(abs(arrays[:,i,4]))<=10*np.max(arrays[:,i,5])]
    # Full fixed-action diagnostics preserve chains and chronological order.
    menu=observed_menu(z['data']);indices=sorted(set([0,len(menu)//2,len(menu)-1]));pairs=menu[indices]
    populations=[draw(z,i,meta['domain']) for i in range(4000)];prob=joint_probability(populations,pairs,chains=4)
    qvalues=[]
    for d in populations:
        s=d.closed_interval_stats(pairs[:,0],pairs[:,1]);p1=s['mass'];delta=s['displacement'];joint=(p1>=.9)&(abs(delta)<=.1*d.sigma)
        qvalues.append(np.r_[p1,delta,joint.astype(float)])
    qnames=[prefix+str(i) for prefix in ['p_','delta_','joint_'] for i in indices]
    qgate=assess(np.asarray(qvalues).reshape(4,1000,-1),qnames,out/'fixed-action-diagnostics',includes_functionals=False)
    rare_unresolved=bool(np.any((prob['joint_lower']==0)|(prob['joint_lower']==1)))
    summaries=[]
    for i,eta in enumerate(c['etas']):
        a=arrays[:,i,:5];q=np.quantile(a,[.025,.5,.975],axis=0)
        summaries.append(dict(eta=eta,lower=q[0].tolist(),median=q[1].tolist(),upper=q[2].tolist(),width_of_median_endpoints=float(q[1,1]-q[1,0]),scope='pointwise descriptive posterior summary; gate below controls qualification'))
    record=dict(cohort=cohort,draws=4000,chains=4,finite_path_rows=48000,unconstrained_solves=4000,numerical_passed=numeric,
       state_terminal_passed=True,functional_diagnostics=quality,numerically_flat_price_etas=flat_prices,
       functional_qualified=bool(numeric and quality['passed'] and not flat_prices),q_diagnostics=qgate,
       fixed_action_q=prob['joint_lower'].tolist(),fixed_action_MCSE=prob['mcse'].tolist(),empirical_constant_event_unresolved=rare_unresolved,
       operational_qualified=False,independent_decision_bank_tested=False,
       seconds=time.perf_counter()-start,cpu_seconds=time.process_time()-cpu,source_fit_sha256=sha(base/cohort/'parameters.npz'),
       scientific_R=0,scope='engineering Monte Carlo diagnostics on archived observations; no calibration or performance claim')
    write_json(out/'summary.json',record);write_json(out/'pointwise-summary.json',summaries);print(record,flush=True)
