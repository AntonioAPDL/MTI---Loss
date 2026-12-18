"""Post-gate boundary-noise audit; preserves registered results and policies."""
import json,time
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr
from .worker import OUT,config
from .controller import charge
from ..storage import write_json,sha


def inspect(a):
    t=a[:,:,3];tol=2e-13;eta=config()['primary_eta'];finite=bool(np.isfinite(t).all())
    if not finite:return dict(finite=False,numerically_boundary_locked=False)
    sign=-1 if np.median(t)<0 else 1;distance=abs(t-sign*eta)
    return dict(finite=True,root_standardized_residual_tolerance=tol,solver_source='comp_validation/native_src/mixture.cpp: root()',boundary_sign=sign,maximum_boundary_distance=float(distance.max()),tilt_range=float(np.ptp(t)),draws_outside_four_root_tolerances=int(np.sum(distance>4*tol)),numerically_boundary_locked=bool(distance.max()<=4*tol and np.ptp(t)<=4*tol),interpretation='variation within the root stopping tolerance cannot qualify stochastic tilt ESS; unobserved departures remain unresolved, not proved impossible')


def run(label='functional-boundary-audit',include_cases=True):
    if include_cases and not (OUT/'scientific/manifest.json').exists() and not list((OUT/'scientific').glob('*NOT_RUN.json')):raise RuntimeError('final boundary audit requires a sealed study or explicit NOT RUN')
    start=time.process_time();rows=[];latest={}
    for p in sorted((OUT/'target-diagnostics').glob('*/summary.json')):
        r=json.loads(p.read_text())
        if r['group'] not in latest or r['draws']>latest[r['group']]['draws']:latest[r['group']]=r
    for group,r in latest.items():
        arrays=[]
        for c in range(4):
            with np.load(OUT/'targets'/f'targets-{group}-c{c}-B{r["draws"]}'/'values.npz') as z:arrays.append(z['values'])
        audit=inspect(np.stack(arrays));rows.append(dict(group=group,draws=r['draws'],registered_gate_pass=r['passed'],interpreted_full_functional_pass=bool(r['passed'] and not audit['numerically_boundary_locked']),**audit))
    cases=[]
    if include_cases:
        for p in sorted((OUT/'scientific/cases').glob('*/prediction/DPM/functional/values.npz')):
            with np.load(p) as z:audit=inspect(z['values'])
            summary_path=p.parent/'summary.json';summary=json.loads(summary_path.read_text()) if summary_path.exists() else {};cases.append(dict(case=p.parents[3].name,extraction_summary_available=summary_path.exists(),registered_local_gate_pass=summary.get('qualified',False),global_full_functional_qualified=False,**audit))
    h=.04;c=.9;z=brentq(lambda z:ndtr(z-h)-ndtr(-z-h)-c,0.,15.);displacement=((ndtr(z-2*h)-ndtr(-z-2*h))/c-1)/np.sqrt(np.expm1(h*h))
    example=dict(log_kernel_variance=h*h,standardized_free_interval_displacement=float(displacement),primary_eta=config()['primary_eta'],constraint_inactive=bool(abs(displacement)<config()['primary_eta']),scope='analytic single-lognormal limit within the base support; neighborhoods with bounded residual moments have positive prior mass and positive finite-data likelihood; this is not a new simulated observation or fitted model')
    rec=dict(post_gate_audit=True,scope='diagnostic interpretation only; no stored gate/seed/draw/result or decision policy is changed; global functional qualification was already false before scientific data',registered_engineering_passes=sum(r['registered_gate_pass'] for r in rows),interpreted_engineering_full_passes=sum(r['interpreted_full_functional_pass'] for r in rows),inactive_population_counterexample=example,engineering=rows,scientific_cases=cases,audit_source_sha256=sha(Path(__file__)),CPU_seconds=time.process_time()-start)
    write_json(OUT/(label+'.json'),rec);charge(dict(key=label,exit_code=0,CPU_seconds=rec['CPU_seconds']+1));print(json.dumps(rec,indent=2));return rec


if __name__=='__main__':run()
