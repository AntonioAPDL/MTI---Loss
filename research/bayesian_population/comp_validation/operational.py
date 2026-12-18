"""Full-menu fixed-bank cache checks; original reporting gate is preserved."""
import json,time
import numpy as np
from scipy.stats import binom
from .resources import directory,config
from .closed import probability,evaluate
from .runner import banks,draw
from ..engines import bb,direct_dp,generator
from ..decisions import observed_menu,joint_probability,common_decision
from ..inference import save_fit
from ..storage import write_json,seal


def selected(search,check,cutoff=744):
    for threshold in [.99,.997]:
        eligible=np.flatnonzero(search>=threshold)
        if len(eligible):
            i=int(eligible[0])
            if check[i]>=cutoff/768:return i
    return None


def run():
    c=config();out=directory()/'operational';out.mkdir();rows=[]
    for case in ['ordinary','remote_tail']:
        g=generator(c['engineering_seed'],8,int(case=='remote_tail'));x=np.sort(g.exponential(size=500))
        if case=='remote_tail':x[-5:]=100+np.arange(5);x=np.sort(x)
        menu=observed_menu(x);np.save(out/f'{case}-data.npy',x,allow_pickle=False)
        for model in ['BB','DP']:
            cached=[];reference=[];recs=[];banks_=[]
            for bank in [0,1]:
                seed=int(generator(c['engineering_seed'],8,int(case=='remote_tail'),int(model=='DP'),bank).bit_generator.random_raw());dest=out/f'{case}-{model}-{bank}'
                start=time.perf_counter();cpu=time.process_time()
                ds=bb(x,768,seed) if model=='BB' else direct_dp(x,768,seed,domain='positive')
                fit_wall=time.perf_counter()-start;fit_cpu=time.process_time()-cpu;save_fit({'draws':ds},dest);banks_.append(ds)
                start=time.perf_counter();cpu=time.process_time();ref=joint_probability(ds,menu);ref_wall=time.perf_counter()-start;ref_cpu=time.process_time()-cpu
                start=time.perf_counter();cpu=time.process_time();fast=probability(ds,menu);fast_wall=time.perf_counter()-start;fast_cpu=time.process_time()-cpu
                # Conservative intervals contain direct reference values; away
                # from numerical boundaries individual events must match.
                bracket=bool(np.all(fast['lower']<=ref['joint_upper']+1e-15) and np.all(fast['upper']>=ref['joint_lower']-1e-15))
                rec=dict(case=case,model=model,bank=bank,seed=seed,draws=768,candidates=len(menu),bracket_contains_reference=bracket,
                         max_q_lower_difference=float(np.max(abs(fast['lower']-ref['joint_lower']))),max_q_upper_difference=float(np.max(abs(fast['upper']-ref['joint_upper']))),
                         ambiguous_events=int(fast['ambiguous_count'].sum()),fit_wall=fit_wall,fit_cpu=fit_cpu,reference_wall=ref_wall,reference_cpu=ref_cpu,cached_wall=fast_wall,cached_cpu=fast_cpu,
                         original_quality_gate='unchanged; engineering fixed-bank check only')
                np.savez_compressed(dest/'menu-scores.npz',menu=menu,cached_lower=fast['lower'],cached_upper=fast['upper'],reference_lower=ref['joint_lower'],reference_upper=ref['joint_upper'])
                seal(dest,rec);cached.append(fast);reference.append(ref);recs.append(rec);print(rec,flush=True)
            cutoff=next(k for k in range(769) if 2*binom.sf(k-1,768,.95)+reference[1]['truncation_risk']<=.02)
            r=common_decision(x,*banks_);cached_id=selected(cached[0]['lower'],cached[1]['lower'],cutoff)
            cached_interval=x[[0,-1]].tolist() if cached_id is None else menu[cached_id].tolist()
            rows+=recs;rows.append(dict(case=case,model=model,kind='action comparison',same_action=bool(r['interval']==cached_interval),reference_interval=r['interval'],cached_interval=cached_interval,cutoff=cutoff,fallback=r['fallback'],posterior_only_abstention=common_decision(x,*banks_,posterior_only=True)['interval'] is None))
    # Saved DPM parameters: numerical q equality with chain ordering only. No
    # independent-bank or satisfactory sampling assertion is made for this check.
    law,n,domain,z,digest=next(b for b in banks() if b[0]=='heavy' and b[1]==500)
    ids=[ch*1000+int(i) for ch in range(4) for i in np.linspace(0,999,16)]
    ds=[draw(z,i,domain) for i in ids];menu=observed_menu(z['data'])
    start=time.perf_counter();ref=joint_probability(ds,menu,chains=4);oldtime=time.perf_counter()-start
    start=time.perf_counter();fast=probability(ds,menu,chains=4);newtime=time.perf_counter()-start
    rows.append(dict(case='saved heavy DPM',draws=64,chains=4,candidates=len(menu),reference_wall=oldtime,cached_wall=newtime,
                     max_q_lower_difference=float(np.max(abs(ref['joint_lower']-fast['lower']))),state_qualified=False,operational_qualified=False,scope='fixed bank numerical only'))
    write_json(out/'results.json',rows)
