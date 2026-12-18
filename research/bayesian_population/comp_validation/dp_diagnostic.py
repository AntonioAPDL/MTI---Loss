"""Replay fixed archived weighted banks; separate arithmetic from truncation."""
import json,time
import numpy as np
from pathlib import Path
from ..distributions import WeightedDraw
from ..native import workdir
from ..functional import path as legacy_path
from ..engines import bb,generator
from ..storage import sha,write_json
from .resources import directory,config,inputs
from .weighted import ExactSweep


def restore(bank,j,model='DP'):
    lo,hi=bank['offsets'][j:j+2];x=bank['support'][lo:hi].copy();w=bank['weights'][lo:hi].copy()
    d=WeightedDraw(x,w)
    # Reconstruct the archived finite normalized weights without normalizing a
    # second time. ExactSweep separately normalizes their rational interpretation.
    d.w=w;d.p=np.r_[0.,np.cumsum(w)];d.p[-1]=1.;z=d.x-d.x[0];mid=np.dot(w,z)
    d.mu=float(d.x[0]+mid);d.sigma=float(np.sqrt(np.dot(w,(z-mid)**2)));d.h=np.r_[0.,np.cumsum(w*d.x)]
    d.metadata=dict(model=model,draw=j,source='archived normalized bank')
    if 'truncation' in bank:
        d.metadata.update(dict(zip(['residual_mass','first_moment_bound','second_moment_bound','moment_risk'],bank['truncation'][j].tolist())))
    return d


def run():
    c=config();w=inputs();out=directory()/'dp';out.mkdir();base=w/'engineering-rehearsal-release'
    primary=dict(np.load(base/'DP/draws.npz'));fine=dict(np.load(base/'DP/refinement/draws.npz'));etas=c['etas']+[np.inf]
    rows=[];orig=np.load(base/'DP/path.npz');cols=orig['columns'].tolist();old=orig['values'].reshape(1000,12,-1)
    exact_arrays=[];refined_arrays=[];start=time.perf_counter();cpu=time.process_time()
    cap=1000
    for j in range(cap):
        d,e=restore(primary,j),restore(fine,j)
        a=ExactSweep(d,.9).path(etas);b=ExactSweep(e,.9).path(etas)
        fields=['L','U','width','price','displacement'];aa=np.array([[r[k] for k in fields] for r in a]);bb=np.array([[r[k] for k in fields] for r in b])
        exact_arrays.append(aa);refined_arrays.append(bb)
        comparable=aa[:12,:4];stored=old[j,:, [cols.index(k) for k in fields[:4]]].T
        if stored.shape!=comparable.shape:stored=old[j][:,[cols.index(k) for k in fields[:4]]]
        # Preserve coarse/fine common observed/prefix atoms independently.
        common=set(d.x)&set(e.x)
        ratios=[e.w[np.searchsorted(e.x,x)]/d.w[np.searchsorted(d.x,x)] for x in common]
        row=dict(draw_id=j,sigma=d.sigma,exact_refinement_max_scaled=float(np.max(abs(aa[:,:4]-bb[:,:4]))/d.sigma),
          old_coarse_vs_exact_max_scaled=float(np.max(abs(stored-comparable))/d.sigma),
          common_atoms=len(common),coarse_atoms=len(d.x),fine_atoms=len(e.x),prefix_weight_ratio_spread=float(np.ptp(ratios)),
          coarse_residual=d.metadata['residual_mass'],fine_residual=e.metadata['residual_mass'],
          coarse_ties=sum(r['tie'] for r in a),fine_ties=sum(r['tie'] for r in b))
        rows.append(row)
        if j in [0,9,63,255,999]:
            print(row,flush=True)
            # Stop before exceeding per-invocation limit, preserving the subset.
            elapsed=time.perf_counter()-start
            if j==9 and elapsed/(j+1)*1000>1400:cap=64
        if j+1>=cap:break
    np.savez_compressed(out/'paired-paths.npz',coarse=np.array(exact_arrays),fine=np.array(refined_arrays),fields=np.array(fields),etas=np.array(etas))
    write_json(out/'rows.json',rows)
    worst=max(rows,key=lambda r:r['old_coarse_vs_exact_max_scaled']);j=worst['draw_id']
    for name,bank in [('coarse',primary),('fine',fine)]:
        d=restore(bank,j);r=ExactSweep(d,.9).path(etas)
        write_json(out/f'worst-{name}-exact.json',[{**a,'eta':'infinity' if np.isinf(a['eta']) else a['eta']} for a in r])
        write_json(out/f'worst-{name}-legacy.json',legacy_path([d],c['etas'],.9))
        np.savez_compressed(out/f'worst-{name}-input.npz',support=d.x,weights=d.w)
    # Original BB archived 1000 draws, same target; no fresh observations.
    bank=dict(np.load(base/'BB/draws.npz'));bbold=np.load(base/'BB/path.npz')['values'].reshape(1000,12,-1)
    bbmax=0.;bbrows=[]
    for j in range(1000):
        d=restore(bank,j,'BB');a=ExactSweep(d,.9).path(etas)
        delta=max(abs(r[k]-bbold[j,i,cols.index(k)]) for i,r in enumerate(a[:12]) for k in ['L','U','width','price'])/d.sigma
        bbmax=max(bbmax,delta);bbrows.append(dict(draw_id=j,max_scaled=delta))
    write_json(out/'bb-replay.json',bbrows)
    # Positive, repeated/tiny-weight bank: fixed engineering fixture, not a law study.
    positive=[];g=generator(c['engineering_seed'],6,1)
    for j in range(32):
        x=np.exp(g.normal(size=9));ww=g.exponential(size=9);ww[0]=1e-25
        d=WeightedDraw(x,ww);a=ExactSweep(d,.9).path(etas)
        positive.append(dict(id=j,nonnegative_prices=all(r['price']>=0 for r in a),max_abs_standardized_displacement=max(abs(r['standardized_displacement']) for r in a if r['eta']==0)))
    write_json(out/'positive.json',positive)
    write_json(out/'summary.json',dict(paired_draws=len(rows),rows_per_bank=len(rows)*13,initial_metric=.37689490125469005,
       exact_refinement_max_scaled=max(r['exact_refinement_max_scaled'] for r in rows),fixed_law_legacy_max_scaled=max(r['old_coarse_vs_exact_max_scaled'] for r in rows),
       original_standard_passed=len(rows)==1000 and max(r['exact_refinement_max_scaled'] for r in rows)<=1e-6,
       BB_draws=1000,BB_max_scaled_difference=bbmax,positive_cases=32,seconds=time.perf_counter()-start,cpu_seconds=time.process_time()-cpu,
       worst_draw=worst['draw_id'],source_hashes={'coarse':sha(base/'DP/draws.npz'),'fine':sha(base/'DP/refinement/draws.npz')},
       interpretation='exact given normalized finite binary64 inputs; genuine DP truncation tested separately'))
