"""Side-by-side exact-unit diagnostic repair; fresh phase5 qualification."""
import json,subprocess
from pathlib import Path
import numpy as np
import pandas as pd
from .worker import OUT,config,fixture,load_chain,POP_NAMES,MODEL_NAMES
from .controller import batch,chain_jobs,diagnostic_jobs
from ..storage import write_json,seal,sha


def repair(job):
    raw=OUT/'diagnostics'/job['raw_key'];r=json.loads((raw/'summary.json').read_text());j=r['job']
    out=OUT/'unit-diagnostics'/job['raw_key'];out.mkdir(parents=True,exist_ok=False)
    subprocess.run(['Rscript',str(Path(__file__).with_name('diagnostic_units.R')),str(raw/'rank/diagnostic_input.csv'),str(out/'diagnostics.csv')],check=True,capture_output=True,text=True)
    d=pd.read_csv(out/'diagnostics.csv');v=d.astype(object).where(pd.notna(d),None).to_dict('records')
    rank=bool(np.isfinite(d[['rhat','ess_bulk','ess_tail','mcse_mean']]).all().all() and (d.rhat<=1.01).all() and (d.ess_bulk>=400).all() and (d.ess_tail>=400).all())
    precision=all(a['mcse_mean'] is not None and a['mcse_mean']<=r['thresholds'][a['variable']] for a in v if a['variable'] in r['thresholds'])
    estimable=bool(np.isfinite(d[['rhat','ess_bulk','ess_tail','mcse_mean']]).all().all())
    rec=dict(r,raw_passed=r['passed'],raw_summary_sha256=sha(raw/'summary.json'),state_gate=rank,precision_passed=precision,passed=rank and precision and r['terminal_passed'],variables=v,maximum_Rhat=float(d.rhat.max()) if estimable else 1e99,minimum_ESS=float(d[['ess_bulk','ess_tail']].min().min()) if estimable else 0,diagnostic_units='common exact power-of-two per scalar; physical MCSE restored',requires_fresh_qualification=j['key'].startswith('diagnosis-'))
    write_json(out/'summary.json',rec);seal(out,dict(source_sha256=sha(Path(__file__)),R_sha256=sha(Path(__file__).with_name('diagnostic_units.R')),raw_summary_sha256=sha(raw/'summary.json')));return rec


def repair_jobs(raw_keys):return [dict(kind='targets',target_stage='units',key='units-'+k,raw_key=k,cpu_reserve=300) for k in raw_keys if not (OUT/'unit-diagnostics'/k/'summary.json').exists()]


def latest(prefix='diagnosis'):
    groups={}
    for p in sorted((OUT/'unit-diagnostics').glob(prefix+'-*/summary.json')):
        r=json.loads(p.read_text());group=r['job']['key'].rsplit('-B',1)[0]
        if group not in groups or r['job']['draws']>groups[group]['job']['draws']:groups[group]=r
    return groups


def extend(groups):
    jobs=[];diagnostics=[]
    for group,r in groups.items():
        j=r['job']
        if j['draws']!=8000 or r['passed'] or r['maximum_Rhat']>1.03 or r['minimum_ESS']<200:continue
        phase=group.split('-',1)[0]
        for base in chain_jobs(16000,j['K'],phase,[j['sampler']]):
            if base['fixture']==j['fixture'] and base['prior']==j['prior']:
                original=json.loads((OUT/'chains'/base['key']/'identity.json').read_text());base['_requested_cpu']=original['job']['affinity'];base['_run_key']=base['key']+'-extend16000';jobs.append(base)
        diagnostics.append(dict(j,key=group+'-B16000',draws=16000))
    if jobs:
        print(batch(jobs,16));print(batch(diagnostics,4));print(batch(repair_jobs([d['key'] for d in diagnostics]),4))


def run():
    print(batch(repair_jobs([p.parent.name for p in (OUT/'diagnostics').glob('diagnosis-*/summary.json')]),4))
    extend(latest('diagnosis'))
    candidates={g:r for g,r in latest('diagnosis').items() if r['passed']};jobs=[];selected=[]
    for group,r in candidates.items():
        j=r['job'];selected.append(group)
        for base in chain_jobs(8000,j['K'],'qualification',[j['sampler']]):
            if base['fixture']==j['fixture'] and base['prior']==j['prior']:jobs.append(base)
    write_json(OUT/'independent-qualification-plan.json',dict(engineering_survivors=selected,jobs=jobs,amendment_sha256=sha(Path(__file__).parents[1]/'EXTENDED_DPM_DIAGNOSTIC_UNITS.md'),scientific_observations=0))
    print(batch(jobs,16));allowed={j['key'] for j in jobs};dj=[]
    for j in diagnostic_jobs(8000,20,'qualification')+diagnostic_jobs(8000,40,'qualification',['blocked']):
        if set(j['chain_keys'])<=allowed:dj.append(j)
    print(batch(dj,4));print(batch(repair_jobs([j['key'] for j in dj]),4));extend(latest('qualification'))

