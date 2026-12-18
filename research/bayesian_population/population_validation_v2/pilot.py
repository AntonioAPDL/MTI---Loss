"""Independent reduced operational pilot; truth only after sealed predictions."""
import hashlib,json,math,time,resource
from fractions import Fraction as R
import numpy as np
from .resources import config,directory
from .prediction import predict
from .shards import sources
from ..storage import write_json,verify,sha,canonical
from ..engines import generator
from ..comp_validation.portable import encode


def gates():
    w=directory();paths=['checkpoint.json','exact/summary.json','identities-r2/summary.json','priors/rows.json','q/summary.json','GO_NO_GO.json']
    values={p:json.loads((w/p).read_text()) for p in paths}
    if not values['exact/summary.json']['passed'] or not values['identities-r2/summary.json']['passed'] or not values['q/summary.json']['reference_closed_qualified']:raise RuntimeError('closed pilot prerequisite gate unresolved')
    if len(values['priors/rows.json'])!=15:raise RuntimeError('prior audit incomplete')
    return {p:sha(w/p) for p in paths}


def lock():
    c=config();w=directory();prerequisites=gates()
    # No predictor import of truth; lock is written before first new data.
    record=dict(schema='mti-v2-independent-descriptive-pilot/1',gate_hashes=prerequisites,config_sha256=hashlib.sha256(canonical(c)).hexdigest(),sources=sources(),tier='reduced',operational_R_per_law=4,n=500,functional_R=0,functional_reason='P2 full inference gate unresolved; no retrospective width-only pilot',seed=c['seeds']['pilot_operational'],confirmation=False,primary_rule='original common; RB/adaptive not promoted',forecast_CPU_seconds=1200,worst_case_CPU_seconds=6000,maximum_residual_risk_per_check=768e-8,original_development_R=0,original_confirmation_R=0)
    write_json(w/'pilot-lock.json',record);return record


def run():
    from ..populations import OPERATIONAL,generate,truth
    c=config();lock();out=directory()/'pilot-operational';out.mkdir(exist_ok=False);rows=[];truth_records=[]
    for li,law in enumerate(OPERATIONAL):
        for index in range(4):
            x,metadata=generate(law,500,index,c['seeds']['pilot_operational'],phase=21)
            s=int(generator(c['seeds']['pilot_operational'],22,li,index,0).bit_generator.random_raw());t=int(generator(c['seeds']['pilot_operational'],22,li,index,1).bit_generator.random_raw());dest=out/f'{li}-{index}'
            pred=predict(x,'positive',s,t,dest)
            from .frozen import predict as frozen_predict
            ru=resource.getrusage(resource.RUSAGE_CHILDREN);aux_start=time.process_time()+ru.ru_utime+ru.ru_stime;aux=frozen_predict(x,int(generator(c['seeds']['pilot_operational'],22,li,index,2).bit_generator.random_raw()),out/f'frozen-{li}-{index}');ru=resource.getrusage(resource.RUSAGE_CHILDREN);aux_cpu=time.process_time()+ru.ru_utime+ru.ru_stime-aux_start
            seal_hash=sha(dest/'manifest.json');verify(dest) # truth first read below
            for r in pred['models']:
                row=dict(law=law,index=index,model=r['model'],available=r['available'],prediction_manifest_sha256=seal_hash,CPU_seconds=r['CPU_seconds'],posterior_approved=r.get('posterior_approved',False),fallback=r.get('fallback',False),status=r['status'],variant='primary',search_draws=768,check_draws=768)
                if r['available']:
                    L,U=r['interval'];mult=metadata['multiplier'];p,m,mu,sd=truth(law,np.array([L,U])/mult);mass=float(p[1]-p[0]);retained=float((m[1]-m[0])/mass) if mass>0 else math.nan;d=retained-mu
                    row.update(L=L,U=U,normalized_width=(U-L)/(mult*sd),true_content=mass,true_standardized_displacement=d/sd,content_success=mass>=.9,mean_success=mass>0 and abs(d)<=.1*sd,joint_success=mass>=.9 and abs(d)<=.1*sd,backup_q_lower=r['backup_q_lower'],backup_q_upper=r['backup_q_upper'],latent_count=metadata['latent_count'])
                rows.append(encode(row))
            for model in ['Strict','Dense','Trim1','Range']:
                acts=[a for a in aux if a[0]==model];weights=[R(float(a[3])) for a in acts];total=sum(weights);joint=R(0);cs=R(0);ms=R(0);width=0.
                for act,w in zip(acts,weights):
                    L,U=act[1:3];p,m,mu,sd=truth(law,np.array([L,U])/metadata['multiplier']);mass=float(p[1]-p[0]);delta=float((m[1]-m[0])/mass-mu) if mass>0 else math.inf
                    good_c=mass>=.9;good_m=mass>0 and abs(delta)<=.1*sd;joint+=w*int(good_c and good_m);cs+=w*int(good_c);ms+=w*int(good_m);width+=float(w/total)*(U-L)/(metadata['multiplier']*sd)
                rows.append(dict(law=law,index=index,model=model,available=True,normalized_width=width,joint_success=float(joint/total),content_success=float(cs/total),mean_success=float(ms/total),posterior_approved=None,fallback=None,status='frozen comparator; integrated Dense randomization',CPU_seconds=aux_cpu/4,CPU_accounting='shared frozen comparison child CPU divided equally across four methods',latent_count=metadata['latent_count'],prediction_manifest_sha256=sha(out/f'frozen-{li}-{index}/manifest.json'),weight_sum_rational=str(total),scope='new pilot observations; original policy, rational normalization of represented mixture weights'))
            truth_records.append(dict(law=law,index=index,metadata=metadata,prediction_manifest_sha256=seal_hash));write_json(out/f'{li}-{index}-score.json',rows[-6:])
            if law=='Below' and index<2:
                for variant in [v for v in c['priors'] if v!='primary']:
                    p=predict(x,'positive',s,t,out/f'sensitivity-{li}-{index}-{variant}',variant,models=('DP',))
                    write_json(out/f'sensitivity-{li}-{index}-{variant}-summary.json',p)
            print(dict(law=law,index=index,models=rows[-6:]),flush=True)
    write_json(out/'rows.json',rows);write_json(out/'truth-after-predictions.json',truth_records)
    write_json(out/'summary.json',dict(datasets=24,law_R={k:4 for k in OPERATIONAL},primary_model_attempts=48,frozen_comparator_attempts=96,model_attempts=144,available=sum(r['available'] for r in rows),functional_R=0,original_development_R=0,original_confirmation_R=0,scope='independent descriptive pilot; no superiority/calibration claim; Range separate',sensitivity_datasets=2,sensitivity_extra_DP_specs=4))
