"""Conditional scientific design and AFTER-seal scoring; never imported by fitter."""
import hashlib,json,subprocess,time,resource
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import beta,t
from .worker import ROOT,OUT,WORK,config,seed_for
from .controller import batch,charge
from .unit_diagnostics import latest
from .qualification import independent_consistency
from ..storage import sha,write_json,canonical,verify,seal


def choose():
    old=latest('diagnosis');fresh=latest('qualification');options=[]
    for p in config()['priors']:
        for sampler in config()['samplers']:
            for K in ([20,40] if sampler=='blocked' else [20]):
                groups=[f'qualification-{f}-{p}-{sampler}-K{K}' for f in config()['fixtures']]
                if any(g not in fresh or not independent_consistency(old.get(g.replace('qualification-','diagnosis-',1)),fresh[g])['passed'] for g in groups):continue
                functional=True;decision=True;efficiency=[];retained=8000;proofs={}
                for g in groups:
                    r=fresh[g];retained=max(retained,r['job']['draws']);targets=sorted((OUT/'target-diagnostics').glob(g+'-B*/summary.json'),key=lambda q:json.loads(q.read_text())['draws'])
                    f=json.loads(targets[-1].read_text()) if targets else {};cpath=OUT/'closed-decisions'/('closed-'+g)/'summary.json';c=json.loads(cpath.read_text()) if cpath.exists() else {}
                    functional=functional and bool(f.get('passed'));decision=decision and bool(c.get('probability_qualified'))
                    cpu=0.
                    for key in r['job']['chain_keys']:
                        rec=json.loads((OUT/'jobs'/(key+'.result.json')).read_text());cpu+=rec['CPU_seconds'];ext=OUT/'jobs'/(key+'-extend16000.result.json')
                        if ext.exists():cpu+=json.loads(ext.read_text())['CPU_seconds']
                    ess=min(min(v['ess_bulk'],v['ess_tail']) for v in r['variables'] if v['variable'] in ['mu','sigma','Q05','Q50','Q95','tail_mass','tail_first','tail_second']);efficiency.append(ess/cpu)
                    proofs[g]=dict(population=sha(OUT/'unit-diagnostics'/r['job']['key']/'summary.json'),functional=sha(targets[-1]) if targets else None,closed=sha(cpath) if cpath.exists() else None)
                if functional or decision:options.append(dict(controls=dict(prior=p,sampler=sampler,K=K,retained=retained,functional_qualified=functional,decision_qualified=decision),median_minimum_population_ESS_per_CPU=float(np.median(efficiency)),proofs=proofs))
    options.sort(key=lambda r:(-r['median_minimum_population_ESS_per_CPU'],r['controls']['prior'],r['controls']['sampler'],r['controls']['K']))
    return dict(selected=options[0] if options else None,eligible=options,criterion='all four independently confirmed fixture banks; target-specific gates; median minimum population ESS/CPU, no scientific outcomes')


def oracle(law):
    from ..populations import oracle as existing
    if law in ['normal','heavy','split']:return existing(law)
    return None


def score_prediction(prediction,law,metadata):
    # This function is never reachable from comparison_fit. Its caller has
    # verified the complete sealed predictions before reading scoring metadata.
    from ..populations import truth
    rows=[];o=oracle(law);mult=metadata['multiplier']
    for model in prediction['models']:
        row=dict(model=model['model'],available=model['available'],posterior_approved=model.get('posterior_approved'),fallback=model.get('fallback'),status=model['status'],functional_available=model.get('functional',{}).get('available',False),functional_qualified=model.get('functional',{}).get('qualified',False),CPU_seconds=model.get('CPU_seconds'))
        I=model.get('interval')
        if I is not None:
            F,M,mu,sd=truth(law,np.asarray(I)/mult);mass=float(F[1]-F[0]);delta=float((M[1]-M[0])/mass-mu) if mass>0 else None
            row.update(L=I[0],U=I[1],normalized_width=(I[1]-I[0])/(mult*sd),true_content=mass,true_standardized_displacement=delta/sd if delta is not None else None,content_success=mass>=.9,mean_success=delta is not None and abs(delta)<=.1*sd,joint_success=mass>=.9 and delta is not None and abs(delta)<=.1*sd)
        else:row.update(available=False,joint_success=False,content_success=False,mean_success=False)
        f=model.get('functional',{})
        if f.get('available') and o:
            q=np.asarray(f['quantiles']);target=np.array([o['L']*mult,o['U']*mult,o['W']*mult,o['displacement']/o['sd']]);scale=np.array([mult*o['sd']]*3+[1.])
            row.update(functional_oracle_available=True,L_error=(q[1,0]-target[0])/scale[0],U_error=(q[1,1]-target[1])/scale[1],width_error=(q[1,2]-target[2])/scale[2],tilt_error=q[1,3]-target[3],L_credible_cover=bool(q[0,0]<=target[0]<=q[2,0]),U_credible_cover=bool(q[0,1]<=target[1]<=q[2,1]),width_credible_cover=bool(q[0,2]<=target[2]<=q[2,2]),tilt_credible_cover=bool(q[0,3]<=target[3]<=q[2,3]),functional_scope='qualified only if flagged; BB/DP/descriptive failures are not promoted')
        else:row['functional_oracle_available']=False
        rows.append(row)
    return rows


def frozen_rows(x,domain,seeds,dest,law,metadata):
    from ..populations import truth
    from fractions import Fraction
    if domain=='positive' and len(x)==500:
        from ..population_validation_v2.frozen import predict
        actions=predict(x,int(seeds['frozen']),dest/'frozen')
        scope='unchanged frozen positive n500 wrapper'
    else:
        actions=[['Range',float(x[0]),float(x[-1]),1],['Trim1',float(x[1]),float(x[-2]),1]];scope='generic order-statistic definition; frozen Strict/Dense wrapper unsupported'
    rows=[]
    for method in ['Strict','Dense','Trim1','Range']:
        a=[r for r in actions if r[0]==method]
        if not a:rows.append(dict(model=method,available=False,status='unavailable_by_design',scope=scope));continue
        weights=[Fraction(float(r[3])) for r in a];total=sum(weights);jc=Fraction(0);cc=Fraction(0);mc=Fraction(0);width=0.
        for r,w in zip(a,weights):
            F,M,mu,sd=truth(law,np.asarray(r[1:3])/metadata['multiplier']);mass=float(F[1]-F[0]);delta=float((M[1]-M[0])/mass-mu) if mass>0 else float('inf');goodc=mass>=.9;goodm=mass>0 and abs(delta)<=.1*sd
            jc+=w*int(goodc and goodm);cc+=w*int(goodc);mc+=w*int(goodm);width+=float(w/total)*(r[2]-r[1])/(metadata['multiplier']*sd)
        rows.append(dict(model=method,available=True,status='frozen' if domain=='positive' and len(x)==500 else 'generic_order_statistic',scope=scope,normalized_width=width,joint_success=float(jc/total),content_success=float(cc/total),mean_success=float(mc/total),randomization='rationally normalized represented weights',weight_sum=str(total)))
    return rows


def lock():
    selection=choose();out=OUT/'scientific';out.mkdir(exist_ok=True)
    if selection['selected'] is None:
        write_json(out/'NOT_RUN.json',dict(status='NOT RUN',reason='no DPM configuration qualified for an inferential target across all four independently confirmed fixtures',selection=selection,scientific_datasets=0));return None
    from .comparison_fit import sources
    record=dict(schema='mti-edpm-independent-exploratory/1',selection=selection,controls=selection['selected']['controls'],entropy=config()['entropy'],phase=6,laws=config()['comparison_laws'],n=config()['comparison_n'],R=16,sources=sources(),protocol_sha256=sha(Path(__file__).parents[1]/'EXTENDED_DPM_COMPARISON_PROTOCOL.md'),confirmation=False,original_development_R=0,original_confirmation_R=0)
    write_json(out/'comparison-lock.json',record);return record

