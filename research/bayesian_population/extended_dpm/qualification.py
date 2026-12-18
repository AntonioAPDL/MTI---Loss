"""Read-only qualification mapping and gated target execution plans."""
import json,fcntl
from pathlib import Path
import numpy as np
from .worker import OUT,fixture,config
from .report import latest_states
from .controller import batch
from ..storage import write_json


def independent_consistency(old,fresh):
    if not old or not old['passed'] or not fresh['passed']:return dict(passed=False,reason='both population/state banks must pass',comparisons=[])
    x,_,_=fixture(fresh['job']['fixture']);sd=float(np.std(x,ddof=1));by={r['variable']:r for r in old['variables']};rows=[]
    for v in fresh['variables']:
        name=v['variable'];other=by[name]
        scale=sd*sd if name=='tail_second' else sd if name in ['mu','sigma','Q05','Q50','Q95','tail_first'] else 1.
        available=v['mcse_mean'] is not None and other['mcse_mean'] is not None
        limit=.01*scale+3*np.hypot(v['mcse_mean'],other['mcse_mean']) if available else None;difference=abs(v['mean']-other['mean'])
        rows.append(dict(variable=name,difference=difference,limit=limit,passed=bool(available and difference<=limit)))
    return dict(passed=all(r['passed'] for r in rows),comparisons=rows,criterion='fresh independent phase5 vs phase4; .01 target scale+3 combined MCSE')


def functional_jobs():
    jobs=[]
    from .unit_diagnostics import latest
    initial=latest('diagnosis')
    for group,summary in latest('qualification').items():
        row=summary['job']
        consistency=independent_consistency(initial.get(group.replace('qualification-','diagnosis-',1)),summary)
        if not consistency['passed']:continue
        state_key=row['key']
        for chain in range(4):
            key=group+f'-c{chain}'
            jobs.append(dict(kind='targets',key='targets-'+key+f'-B{row["draws"]}',chain_key=key,state_key=state_key,state_directory='unit-diagnostics',fixture=row['fixture'],prior=row['prior'],sampler=row['sampler'],draws=row['draws'],K=row['K'],cpu_reserve=7200))
    return jobs


def truncation():
    from .unit_diagnostics import latest as unit_latest
    groups=unit_latest('diagnosis');rows=[]
    for fixture_name in config()['fixtures']:
        x,_,_=fixture(fixture_name);sd=float(np.std(x,ddof=1))
        for p in config()['priors']:
            a=f'diagnosis-{fixture_name}-{p}-blocked-K20';b=f'diagnosis-{fixture_name}-{p}-blocked-K40'
            if a not in groups or b not in groups:continue
            aa=groups[a];bb=groups[b];av=aa['variables'];bv=bb['variables'];by={r['variable']:r for r in bv};diffs=[]
            for v in av:
                name=v['variable']
                if name not in ['mu','sigma','Q05','Q50','Q95','CDF_q10','CDF_q50','CDF_q90','density_median','tail_mass','tail_first','tail_second']:continue
                other=by[name];scale=sd*sd if name=='tail_second' else 1 if name.startswith('CDF') or name in ['density_median','tail_mass'] else sd
                available=v['mcse_mean'] is not None and other['mcse_mean'] is not None
                limit=.01*scale+3*np.hypot(v['mcse_mean'],other['mcse_mean']) if available else None
                difference=abs(v['mean']-other['mean'])
                diffs.append(dict(variable=name,difference=difference,limit=limit,passed=bool(available and difference<=limit)))
            rows.append(dict(fixture=fixture_name,prior=p,K20_group=a,K40_group=b,both_population_state_qualified=aa['passed'] and bb['passed'],both_terminal_passed=aa['terminal_passed'] and bb['terminal_passed'],comparisons=diffs,passed=bool(aa['passed'] and bb['passed'] and all(d['passed'] for d in diffs)),interpretation='finite posterior comparison; not a general infinite-DPM error theorem'))
    return rows


def run_targets(plan_name='functional-plan.json'):
    from .unit_diagnostics import latest
    old=latest('diagnosis');checks={g:independent_consistency(old.get(g.replace('qualification-','diagnosis-',1)),r) for g,r in latest('qualification').items()}
    write_json(OUT/('independent-consistency-'+plan_name),checks)
    jobs=functional_jobs();write_json(OUT/plan_name,dict(jobs=jobs,scope='only independently consistent population/state survivors; no new observations'))
    print(batch(jobs,16))
    from .targets import aggregate
    groups={}
    for job in jobs:
        group=job['chain_key'].rsplit('-c',1)[0];groups.setdefault(group,[]).append(job['key'])
    for group,keys in groups.items():
        B=next(j['draws'] for j in jobs if j['key']==keys[0])
        if (OUT/'target-diagnostics'/(group+f'-B{B}')/'summary.json').exists():continue
        aggregate(group,keys,B)
    if not (OUT/'truncation.json').exists():write_json(OUT/'truncation.json',truncation())


def functional_extensions():
    from .controller import chain_jobs
    from .unit_diagnostics import latest,repair_jobs
    fresh=latest('qualification');jobs=[];diagnostics=[];eligible=[]
    for p in sorted((OUT/'target-diagnostics').glob('*-B8000/summary.json')):
        r=json.loads(p.read_text());gate=r.get('rank_gate');group=r['group']
        if r['passed'] or not r['numerical_passed'] or not gate or not r['price_resolved_above_numerical_error_each_chain']:continue
        vv=gate['variables'];estimable=all(all(v[k] is not None for k in ['rhat','ess_bulk','ess_tail']) for v in vv)
        if not estimable or max(v['rhat'] for v in vv)>1.03 or min(min(v['ess_bulk'],v['ess_tail']) for v in vv)<200:continue
        if fresh[group]['job']['draws']!=8000:continue
        j=fresh[group]['job'];eligible.append(group)
        for base in chain_jobs(16000,j['K'],'qualification',[j['sampler']]):
            if base['fixture']==j['fixture'] and base['prior']==j['prior']:
                identity=json.loads((OUT/'chains'/base['key']/'identity.json').read_text());base['_run_key']=base['key']+'-extend16000';base['_requested_cpu']=identity['job']['affinity'];jobs.append(base)
        diagnostics.append(dict(j,key=group+'-B16000',draws=16000))
    write_json(OUT/'functional-extension-plan.json',dict(eligible=eligible,jobs=jobs,rule='registered single16000 near-gate escalation; no numerically unresolved/constant-price extension'))
    if jobs:
        print(batch(jobs,16));print(batch(diagnostics,4));print(batch(repair_jobs([j['key'] for j in diagnostics]),4));run_targets('functional-plan-extended.json')


def closed_jobs():
    from .unit_diagnostics import latest
    initial=latest('diagnosis');fresh=latest('qualification');jobs=[];trunc=truncation()
    for group,r in fresh.items():
        oldgroup=group.replace('qualification-','diagnosis-',1);old=initial.get(oldgroup);j=r['job']
        if not independent_consistency(old,r)['passed']:continue
        if j['sampler']=='blocked' and not any(t['fixture']==j['fixture'] and t['prior']==j['prior'] and t['passed'] for t in trunc):continue
        jobs.append(dict(kind='targets',target_stage='closed',key='closed-'+group,fixture=j['fixture'],prior=j['prior'],sampler=j['sampler'],K=j['K'],search_keys=old['job']['chain_keys'],check_keys=j['chain_keys'],state_keys=[old['job']['key'],j['key']],state_directory='unit-diagnostics',cpu_reserve=7200))
    return jobs


def run_closed():
    write_json(OUT/'truncation.json',truncation());jobs=closed_jobs();write_json(OUT/'closed-plan.json',dict(jobs=jobs,independent_search_check=True,scientific_observations=0));print(batch(jobs,16))


if __name__=='__main__':
    import sys
    lock=(OUT/'controller.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    if sys.argv[1]=='plan':print(json.dumps(functional_jobs(),indent=2))
    elif sys.argv[1]=='targets':run_targets();functional_extensions()
    elif sys.argv[1]=='closed-plan':print(json.dumps(closed_jobs(),indent=2))
    elif sys.argv[1]=='closed':run_closed()
    elif sys.argv[1]=='truncation':write_json(OUT/'truncation.json',truncation())
    else:raise ValueError('unknown stage')
