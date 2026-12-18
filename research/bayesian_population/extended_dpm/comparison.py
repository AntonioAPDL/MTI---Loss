"""Conditional scientific design and AFTER-seal scoring; never imported by fitter."""
import hashlib,json,subprocess,time,resource
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import beta,t
from .worker import ROOT,OUT,WORK,config,seed_for,POP_NAMES
from .controller import batch,charge
from .unit_diagnostics import latest
from .qualification import independent_consistency
from ..storage import sha,write_json,canonical,verify,seal


def choose():
    old=latest('diagnosis');fresh=latest('qualification');options=[]
    for p in config()['priors']:
        for sampler in config()['samplers']:
            for K in ([20,40] if sampler=='blocked' else [20]):
                if sampler=='blocked':
                    checks=json.loads((OUT/'truncation.json').read_text())
                    if any(not any(r['fixture']==f and r['prior']==p and r['passed'] for r in checks) for f in config()['fixtures']):continue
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
                    ess=min(min(v['ess_bulk'],v['ess_tail']) for v in r['variables'] if v['variable'] in POP_NAMES);efficiency.append(ess/cpu)
                    proofs[g]=dict(population=sha(OUT/'unit-diagnostics'/r['job']['key']/'summary.json'),functional=sha(targets[-1]) if targets else None,closed=sha(cpath) if cpath.exists() else None)
                if functional or decision:options.append(dict(controls=dict(prior=p,sampler=sampler,K=K,retained=retained,functional_qualified=functional,decision_qualified=decision),median_minimum_population_ESS_per_CPU=float(np.median(efficiency)),proofs=proofs))
    options.sort(key=lambda r:(-r['median_minimum_population_ESS_per_CPU'],r['controls']['prior'],r['controls']['sampler'],r['controls']['K']))
    return dict(selected=options[0] if options else None,eligible=options,criterion='all four independently confirmed fixture banks; target-specific gates; median minimum population ESS/CPU, no scientific outcomes')


def oracle(law):
    from .comparison_truth import oracle as independent
    return independent(law)


def score_prediction(prediction,law,metadata):
    # This function is never reachable from comparison_fit. Its caller has
    # verified the complete sealed predictions before reading scoring metadata.
    from ..populations import truth
    rows=[];o=oracle(law);mult=metadata['multiplier']
    for model in prediction['models']:
        row=dict(model=model['model'],available=model['available'],interval_applicable=model.get('interval_applicable',True),posterior_approved=model.get('posterior_approved'),fallback=model.get('fallback'),status=model['status'],functional_available=model.get('functional',{}).get('available',False),functional_qualified=model.get('functional',{}).get('qualified',False),CPU_seconds=model.get('CPU_seconds'))
        I=model.get('interval')
        if I is not None:
            F,M,mu,sd=truth(law,np.asarray(I)/mult);mass=float(F[1]-F[0]);delta=float((M[1]-M[0])/mass-mu) if mass>0 else None
            row.update(L=I[0],U=I[1],normalized_width=(I[1]-I[0])/(mult*sd),true_content=mass,true_standardized_displacement=delta/sd if delta is not None else None,content_success=mass>=.9,mean_success=delta is not None and abs(delta)<=.1*sd,joint_success=mass>=.9 and delta is not None and abs(delta)<=.1*sd)
        else:row.update(available=False,joint_success=None if not row['interval_applicable'] else False,content_success=None if not row['interval_applicable'] else False,mean_success=None if not row['interval_applicable'] else False)
        f=model.get('functional',{})
        row['functional_case_gate_passed']=f.get('case_gate_passed',False)
        row['posterior_predictive_CDF_discrepancy']=model.get('adequacy',{}).get('maximum_CDF_discrepancy')
        row.update({k:v for k,v in f.get('endpoint_resolution',{}).items() if k!='scope'})
        if f.get('available') and o:
            q=np.asarray(f['quantiles']);target=np.array([o['L']*mult,o['U']*mult,o['W']*mult,o['displacement']/o['sd']]);scale=np.array([mult*o['sd']]*3+[1.])
            row.update(functional_oracle_available=True,L_error=(q[1,0]-target[0])/scale[0],U_error=(q[1,1]-target[1])/scale[1],width_error=(q[1,2]-target[2])/scale[2],tilt_error=q[1,3]-target[3],price_error=(q[1,4]-o['price']*mult)/scale[2],L_credible_cover=bool(q[0,0]<=target[0]<=q[2,0]),U_credible_cover=bool(q[0,1]<=target[1]<=q[2,1]),width_credible_cover=bool(q[0,2]<=target[2]<=q[2,2]),tilt_credible_cover=bool(q[0,3]<=target[3]<=q[2,3]),price_credible_cover=bool(q[0,4]<=o['price']*mult<=q[2,4]),functional_scope='qualified only if flagged; BB/DP/descriptive failures are not promoted')
        else:row['functional_oracle_available']=False
        rows.append(row)
    return rows


def frozen_predict(x,domain,seeds,dest):
    saved=dest/'reference-prediction.json'
    if saved.exists():
        prediction=json.loads(saved.read_text())
        reference=dest/('frozen' if domain=='positive' and len(x)==500 else 'generic-order-statistics');verify(reference)
        if prediction['actions']!=json.loads((reference/'actions.json').read_text()) or prediction['reference_manifest_sha256']!=sha(reference/'manifest.json'):raise RuntimeError('reference record differs from sealed actions')
        return prediction
    if domain=='positive' and len(x)==500:
        from ..population_validation_v2.frozen import predict
        before=resource.getrusage(resource.RUSAGE_CHILDREN)
        try:actions=predict(x,int(seeds['frozen']),dest/'frozen')
        finally:
            after=resource.getrusage(resource.RUSAGE_CHILDREN);charge(dict(key='frozen-reference-child-'+dest.name,exit_code=0 if (dest/'frozen/manifest.json').exists() else 1,CPU_seconds=after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime+.05))
        scope='unchanged frozen positive n500 wrapper'
    else:
        actions=[['Range',float(x[0]),float(x[-1]),1],['Trim1',float(x[1]),float(x[-2]),1]];scope='generic order-statistic definition; frozen Strict/Dense wrapper unsupported'
        d=dest/'generic-order-statistics';d.mkdir();write_json(d/'actions.json',actions);seal(d,dict(scope=scope,data_sha256=hashlib.sha256(np.asarray(x).tobytes()).hexdigest(),predictions_sealed_before_score=True));verify(d)
    reference=dest/('frozen' if domain=='positive' and len(x)==500 else 'generic-order-statistics')
    prediction=dict(actions=actions,scope=scope,reference_manifest_sha256=sha(reference/'manifest.json'));write_json(saved,prediction);return prediction


def frozen_rows(prediction,law,metadata):
    from ..populations import truth
    from fractions import Fraction
    actions=prediction['actions'];scope=prediction['scope']
    rows=[]
    for method in ['Strict','Dense','Trim1','Range']:
        a=[r for r in actions if r[0]==method]
        if not a:rows.append(dict(model=method,available=False,status='unavailable_by_design',scope=scope));continue
        weights=[Fraction(float(r[3])) for r in a];total=sum(weights);jc=Fraction(0);cc=Fraction(0);mc=Fraction(0);width=0.
        for r,w in zip(a,weights):
            F,M,mu,sd=truth(law,np.asarray(r[1:3])/metadata['multiplier']);mass=float(F[1]-F[0]);delta=float((M[1]-M[0])/mass-mu) if mass>0 else float('inf');goodc=mass>=.9;goodm=mass>0 and abs(delta)<=.1*sd
            jc+=w*int(goodc and goodm);cc+=w*int(goodc);mc+=w*int(goodm);width+=float(w/total)*(r[2]-r[1])/(metadata['multiplier']*sd)
        rows.append(dict(model=method,available=True,status='frozen' if scope=='unchanged frozen positive n500 wrapper' else 'generic_order_statistic',scope=scope,normalized_width=width,joint_success=float(jc/total),content_success=float(cc/total),mean_success=float(mc/total),randomization='rationally normalized represented weights',weight_sum=str(total)))
    return rows


def lock():
    selection=choose();out=OUT/'scientific';out.mkdir(exist_ok=True)
    existing=out/'comparison-lock.json'
    if existing.exists():return json.loads(existing.read_text())
    if selection['selected'] is None:
        write_json(out/'NOT_RUN.json',dict(status='NOT RUN',reason='no DPM configuration qualified for an inferential target across all four independently confirmed fixtures',selection=selection,scientific_datasets=0));return None
    from .comparison_fit import sources
    source_map=sources();source_map.update({n:sha(Path(__file__).with_name(n)) for n in ['comparison.py','comparison_truth.py','comparison_report.py']});source_map['populations.py']=sha(Path(__file__).parents[1]/'populations.py')
    record=dict(schema='mti-edpm-independent-exploratory/1',source_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),configuration_sha256=sha(Path(__file__).parents[1]/'extended-dpm-v1.json'),selection=selection,controls=selection['selected']['controls'],entropy=config()['entropy'],phase=6,laws=config()['comparison_laws'],n=config()['comparison_n'],R=16,sources=source_map,protocol_sha256=sha(Path(__file__).parents[1]/'EXTENDED_DPM_COMPARISON_PROTOCOL.md'),confirmation=False,original_development_R=0,original_confirmation_R=0)
    write_json(out/'comparison-lock.json',record);return record


def ready():
    for name,prefix in [('functional-plan.json','targets'),('functional-plan-extended.json','targets'),('closed-plan.json','closed-decisions')]:
        p=OUT/name
        if name=='functional-plan-extended.json' and not p.exists():continue
        if not p.exists():raise RuntimeError('qualification still incomplete: '+name)
        plan=json.loads(p.read_text())
        for job in plan['jobs']:
            if not (OUT/prefix/job['key']/'summary.json').exists():raise RuntimeError('qualification output missing: '+job['key'])


def validate_sources(record):
    from .comparison_fit import sources
    actual=sources();actual.update({name:sha(Path(__file__).with_name(name)) for name in ['comparison.py','comparison_truth.py','comparison_report.py']});actual['populations.py']=sha(Path(__file__).parents[1]/'populations.py')
    if actual!=record['sources'] or sha(Path(__file__).parents[1]/'EXTENDED_DPM_COMPARISON_PROTOCOL.md')!=record['protocol_sha256'] or sha(Path(__file__).parents[1]/'extended-dpm-v1.json')!=record['configuration_sha256']:raise RuntimeError('scientific sources/protocol/configuration changed after lock')


def forecast(record):
    existing=OUT/'scientific/resource-forecast.json'
    if existing.exists():return json.loads(existing.read_text())
    controls=record['controls'];fit=[];extract=[]
    for fixture in config()['fixtures']:
        g=f'qualification-{fixture}-{controls["prior"]}-{controls["sampler"]}-K{controls["K"]}';r=latest('qualification')[g];cpu=0.
        for key in r['job']['chain_keys']:
            cpu+=json.loads((OUT/'jobs'/(key+'.result.json')).read_text())['CPU_seconds'];p=OUT/'jobs'/(key+'-extend16000.result.json')
            if p.exists():cpu+=json.loads(p.read_text())['CPU_seconds']
        fit.append(cpu*(2000+controls['retained'])/(2000+r['job']['draws']))
        files=list((OUT/'jobs').glob('targets-'+g+'-c*-B'+str(r['job']['draws'])+'.result.json'));extract.append(sum(json.loads(p.read_text())['CPU_seconds'] for p in files)*controls['retained']/r['job']['draws'])
    expected=2*max(fit)+max(extract)+150
    # Add50% headroom for unseen shapes/diagnostics; a per-case extraction
    # resource gate records functional unavailability rather than running forever.
    projected=1.5*expected*192;used=sum(float(r['CPU_seconds']) for r in __import__('research.bayesian_population.extended_dpm.controller',fromlist=['records']).records())
    allocation=max(112*3600,projected)
    rec=dict(case_measured_upper_forecast=expected,headroom=1.5,planned_cases=192,projected_CPU_seconds=projected,comparison_allocation_seconds=allocation,reallocated_from_unused_diagnosis_qualification=allocation>112*3600,global_used_before=used,global_cap=config()['cpu_cap_seconds'],whole_panel_affordable=used+projected+7200<=config()['cpu_cap_seconds'],n500_tier_affordable=used+projected/2+7200<=config()['cpu_cap_seconds'],functional_case_cap_seconds=1800,case_job_reservation_seconds=7200)
    write_json(OUT/'scientific/resource-forecast.json',rec);return rec


def run():
    start_wall=time.monotonic()
    ready()
    if subprocess.check_output(['git','status','--porcelain'],cwd=ROOT,text=True).strip():raise RuntimeError('commit validated scientific source before registering observations')
    record=lock()
    if record is None:return
    validate_sources(record)
    if (OUT/'scientific/summary.json').exists():
        verify(OUT/'scientific')
        print('Completed sealed comparison already exists; no new work or overwritten receipts.');return
    resource_plan=forecast(record)
    if not resource_plan['n500_tier_affordable']:
        write_json(OUT/'scientific/RESOURCE_NOT_RUN.json',dict(reason='even complete16/law n500 tier exceeds remaining total256h',forecast=resource_plan));return
    from ..populations import generate
    from ..comp_validation.portable import encode
    out=OUT/'scientific';rows=[];registrations=[];spent_start=resource_plan['global_used_before'];stopped=False
    for ni,n in enumerate(record['n']):
        if stopped:break
        if n==100 and not resource_plan['whole_panel_affordable']:break
        for li,law in enumerate(record['laws']):
            scored_file=out/f'cell-{ni}-{li}-scored.json'
            if scored_file.exists():
                rows+=json.loads(scored_file.read_text());registrations+=json.loads((out/f'cell-{ni}-{li}-registered.json').read_text());continue
            used=sum(r['CPU_seconds'] for r in __import__('research.bayesian_population.extended_dpm.controller',fromlist=['records']).records())
            if used-spent_start+16*7200>resource_plan['comparison_allocation_seconds'] or used+16*7200+7200>config()['cpu_cap_seconds']:
                write_json(out/'RESOURCE_STOP.json',dict(before_n=n,before_law=law,completed_datasets=len(registrations),reason='next whole16-case cell reservation exceeds authorized allocation'));stopped=True;break
            validate_sources(record)
            jobs=[];cell=[]
            for index in range(16):
                ordinal=ni*96+li*16+index;case=hashlib.sha256(canonical([record['entropy'],6,ordinal])).hexdigest()[:20];d=out/'cases'/case;d.mkdir(parents=True,exist_ok=True)
                x,metadata=generate(law,n,index,record['entropy'],phase=6);input_file=d/'data.npy'
                if input_file.exists():
                    if not np.array_equal(np.load(input_file),x):raise RuntimeError('changed scientific observation')
                else:np.save(input_file,x,allow_pickle=False)
                seeds={name:seed_for('comparison',1000,ordinal,i) for i,name in enumerate(['dpm_search','dpm_check','iid_search','iid_check','iid_functional','frozen'])}
                domain='real' if law=='normal' else 'positive';j=dict(kind='targets',target_stage='scientific',key='scientific-'+case,data_file=str(input_file),domain=domain,controls=record['controls'],seeds=seeds,destination=str(d/'prediction'),cpu_reserve=7200)
                jobs.append(j);cell.append(dict(case=case,law=law,n=n,index=index,metadata=metadata,domain=domain,seeds=seeds,data_sha256=hashlib.sha256(x.tobytes()).hexdigest()))
            write_json(out/f'cell-{ni}-{li}-registered.json',cell)
            receipt=batch(jobs,16);print(receipt)
            if not (out/f'cell-{ni}-{li}-resources.json').exists():write_json(out/f'cell-{ni}-{li}-resources.json',receipt)
            # Every prediction, including frozen/generic references, is sealed
            # BEFORE its scoring metadata are read by the scoring functions.
            references={}
            cellrows=[]
            for item in cell:
                d=out/'cases'/item['case'];x=np.load(d/'data.npy');verify(d/'prediction');references[item['case']]=frozen_predict(x,item['domain'],item['seeds'],d)
            for item in cell:
                d=out/'cases'/item['case'];verify(d/'prediction');prediction=json.loads((d/'prediction/prediction.json').read_text());scored=score_prediction(prediction,item['law'],item['metadata'])+frozen_rows(references[item['case']],item['law'],item['metadata'])
                for row in scored:row.update(case=item['case'],law=item['law'],n=item['n'],index=item['index'],latent_count=item['metadata']['latent_count'],prediction_manifest_sha256=sha(d/'prediction/manifest.json'),reference_manifest_sha256=references[item['case']]['reference_manifest_sha256'] if row['model'] in ['Strict','Dense','Trim1','Range'] else None)
                write_json(d/'scores.json',encode(scored));rows+=scored;cellrows+=scored;registrations.append(item)
            write_json(scored_file,encode(cellrows));print(dict(completed_cell=(law,n),datasets=len(registrations)),flush=True)
    write_json(out/'rows.json',encode(rows));write_json(out/'completed-registration.json',registrations);write_json(out/'summary.json',dict(datasets=len(registrations),wall_seconds=time.monotonic()-start_wall,confirmation=False,original_development_R=0,original_confirmation_R=0,scope='independent exploratory panel; no calibration/superiority claim'))
    seal(out,dict(comparison_lock_sha256=sha(out/'comparison-lock.json'),summary_sha256=sha(out/'summary.json'),scope='completed exploratory study including all partial/failure/backup evidence'))


if __name__=='__main__':
    import sys,fcntl
    lockfile=(OUT/'controller.lock').open('a');fcntl.flock(lockfile,fcntl.LOCK_EX|fcntl.LOCK_NB)
    if sys.argv[1]=='choose':print(json.dumps(choose(),indent=2))
    elif sys.argv[1]=='run':
        cpu=time.process_time();code=0
        try:run()
        except BaseException:code=1;raise
        finally:charge(dict(key='comparison-parent-wrapper',exit_code=code,CPU_seconds=time.process_time()-cpu+.05,scope='measured parent CPU including conservative overlap with already charged batch parent overhead; frozen child CPU charged separately'))
    else:raise ValueError('unknown action')

