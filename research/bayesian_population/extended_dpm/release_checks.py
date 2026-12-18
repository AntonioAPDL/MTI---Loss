"""Read-only protection, completed-artifact and gate-provenance audit."""
import hashlib,json,resource,stat,subprocess,time
from pathlib import Path
import numpy as np
from .worker import ROOT,OUT
from .controller import charge,records
from ..storage import sha,verify,write_json


def scientific_links(registrations=None,rows=None):
    """Check registered identities and seal references, without fitting or scoring."""
    from .comparison import validate_sources
    from .comparison_fit import sources
    from ..engines import generator
    study=OUT/'scientific';lock=json.loads((study/'comparison-lock.json').read_text());validate_sources(lock)
    if registrations is None:registrations=json.loads((study/'completed-registration.json').read_text())
    if rows is None:rows=json.loads((study/'rows.json').read_text())
    source=sources();errors=[];references={};seeds=[];models_by_case={}
    for item in registrations:
        case=item['case'];d=study/'cases'/case;prediction=json.loads((d/'prediction/prediction.json').read_text());identity=prediction['identity']
        expected=dict(data_sha256=item['data_sha256'],domain=item['domain'],controls=lock['controls'],seeds=item['seeds'],sources=source)
        if identity!=expected:errors.append(dict(case=case,error='prediction identity differs from registered data/domain/controls/seeds/sources'))
        for p in [d/'data.npy',d/'prediction/data.npy']:
            if hashlib.sha256(np.load(p,allow_pickle=False).tobytes()).hexdigest()!=item['data_sha256']:errors.append(dict(case=case,error='observation bytes differ',path=str(p.relative_to(OUT))))
        by_model={r['model']:r for r in prediction['models']}
        if set(by_model)!={'DPM','BB','DP'}:errors.append(dict(case=case,error='posterior model keys differ'))
        for index,model in enumerate(['BB','DP']):
            actual=by_model[model]['posterior_stream_seeds'];derived={purpose:int(generator(int(item['seeds'][purpose]),771,index).bit_generator.random_raw()) for purpose in ['iid_search','iid_check','iid_functional']}
            if actual!=derived:errors.append(dict(case=case,error='model/purpose seed recipe differs',model=model))
            seeds.extend(actual.values())
        ref=json.loads((d/'reference-prediction.json').read_text());directory=d/('frozen' if (d/'frozen').exists() else 'generic-order-statistics');reference_sha=sha(directory/'manifest.json')
        if ref['reference_manifest_sha256']!=reference_sha or ref['actions']!=json.loads((directory/'actions.json').read_text()):errors.append(dict(case=case,error='reference record differs from sealed actions/manifest'))
        references[case]=dict(prediction_sha=sha(d/'prediction/manifest.json'),reference_sha=reference_sha,item=item);models_by_case[case]=[]
    for row in rows:
        case=row['case']
        if case not in references:errors.append(dict(case=case,error='score has no registered prediction'));continue
        r=references[case];models_by_case[case].append(row['model'])
        if any(row[k]!=r['item'][k] for k in ['law','n','index']):errors.append(dict(case=case,error='score identity differs'))
        if row['prediction_manifest_sha256']!=r['prediction_sha']:errors.append(dict(case=case,error='score prediction-manifest reference differs'))
        if row.get('reference_manifest_sha256') is not None and row['reference_manifest_sha256']!=r['reference_sha']:errors.append(dict(case=case,error='score frozen/generic reference differs'))
    expected_models={'DPM','BB','DP','Strict','Dense','Trim1','Range'}
    for case,models in models_by_case.items():
        if len(models)!=7 or set(models)!=expected_models:errors.append(dict(case=case,error='missing/duplicate method or silently omitted case'))
    unique=len(seeds)==len(set(seeds))
    if not unique:errors.append(dict(error='repeated IID model/purpose stream seed'))
    return dict(passed=not errors,cases_checked=len(registrations),score_prediction_references_checked=len(rows),IID_model_purpose_seeds_checked=len(seeds),all_actual_IID_model_purpose_seeds_distinct=unique,comparison_lock_sha256=sha(study/'comparison-lock.json'),errors=errors,scope='data/control/source/seed identity and seal crosslinks; not a proof of model adequacy or RNG statistical independence')


def recovery_verification():
    d=OUT/'controller-scan-recovery'
    if not (d/'plan.json').exists():return dict(passed=True,scope='no operational interruption recovery')
    if not (d/'resume-receipt.json').exists():return dict(passed=False,error='operational recovery is incomplete')
    p=json.loads((d/'plan.json').read_text());r=json.loads((d/'resume-receipt.json').read_text());tests=json.loads((d/'operational-tests.json').read_text());errors=[]
    for name,digest in p['prefix_files'].items():
        if sha(OUT/name)!=digest:errors.append('preserved prefix changed: '+name)
    for name,digest in p['completed_cells'].items():
        if sha(OUT/'scientific'/name)!=digest:errors.append('completed cell changed: '+name)
    for v in p['original_completed_cases']:
        if sha(OUT/'scientific/cases'/v['case']/'prediction/manifest.json')!=v['prediction_manifest_sha256']:errors.append('original completed prediction changed: '+v['case'])
        if sha(OUT/'jobs'/('scientific-'+v['case']+'.result.json'))!=v['job_result_sha256']:errors.append('original completed job receipt changed: '+v['case'])
    if not r['passed'] or sha(d/'plan.json')!=r['plan_sha256'] or sha(d/'resume-invocations.json')!=r['resume_invocations_sha256']:errors.append('recovery receipt/plan/invocations differ')
    if sha(d/'resume.py')!=r['resume_source_sha256'] or sha(d/'prepare.py')!=p['recovery_source_sha256']:errors.append('recovery source differs')
    if not tests['passed'] or sha(OUT/'controller-operational-recovery-tests.log')!=tests['log_sha256'] or sha(Path(__file__).with_name('controller.py'))!=tests['controller_source_sha256'] or sha(Path(__file__).with_name('controller_tests.py'))!=tests['tests_source_sha256']:errors.append('operational regression receipt is stale/failed')
    ledger=records();charges={j['key']:sum(v['CPU_seconds'] for v in ledger if v['key']==j['key']) for j in p['jobs']}
    if any(charges[j['key']]<0 or charges[j['key']]>j['cpu_reserve'] for j in p['jobs']):errors.append('interrupted+resumed whole-case CPU charge exceeds original cap')
    return dict(passed=not errors,prefix_files_verified_unchanged=len(p['prefix_files']),original_completed_cases_verified_unchanged=len(p['original_completed_cases']),completed_cells_verified_unchanged=len(p['completed_cells']),operational_tests=tests['tests'],resumed_case_CPU_charges=charges,errors=errors,scope='same-seed checkpoint continuation after a sampled filesystem monitor race; all original evidence retained')


def run(label='release-checks'):
    start=time.process_time();before=resource.getrusage(resource.RUSAGE_CHILDREN)
    baseline=json.loads((OUT/'baseline_files.json').read_text());bad=[]
    for r in baseline:
        p=ROOT/r['path']
        if not p.exists() or sha(p)!=r['sha256'] or stat.S_IMODE(p.stat().st_mode)!=r['mode']:bad.append(r['path'])
    frozen=subprocess.run(['sha256sum','-c','frozen.sha'],cwd=ROOT/'run16',capture_output=True,text=True)
    companions=[]
    for name,expected in [('RQR-GIBBS','150a7b7d8da2ebba61fed66674c8a044e550c33d'),('MTI-EXTENSIONS','488d072507f977362ba6c2890e02692e81df9d72')]:
        path=ROOT.parent/name;head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=path,text=True).strip();status=subprocess.check_output(['git','status','--porcelain'],cwd=path,text=True)
        companions.append(dict(repository=name,head=head,expected=expected,clean=not status.strip(),passed=head==expected and not status.strip()))
    seals=[];errors=[]
    for p in sorted(OUT.rglob('manifest.json')):
        if 'isolated-build' in p.parts:continue
        try:verify(p.parent);seals.append(str(p.parent.relative_to(OUT)))
        except (RuntimeError,KeyError,ValueError) as exc:errors.append(dict(path=str(p.parent.relative_to(OUT)),error=repr(exc)))
    provenance=[]
    for p in sorted((OUT/'targets').glob('*/summary.json')):
        r=json.loads(p.read_text());j=r['job'];actual=OUT/j.get('state_directory','diagnostics')/j['state_key']/'summary.json';s=json.loads(actual.read_text())
        provenance.append(dict(target=j['key'],directory_used=j.get('state_directory','diagnostics'),actual_gate_sha256=sha(actual),actual_gate_passed=s['passed'],recorded_raw_gate_sha256=r.get('state_gate_sha256'),note='original summary field hashes raw diagnostics; job explicitly selects corrected gate directory; both preserved'))
    crosslinks=scientific_links() if (OUT/'scientific/manifest.json').exists() else dict(passed=bool(list((OUT/'scientific').glob('*NOT_RUN.json'))),scope='scientific study not run or not yet terminal')
    if (OUT/'scientific/manifest.json').exists():
        from .score_audit import run as policy_score_audit
        independent_scores=policy_score_audit()
    else:
        independent_scores=dict(passed=crosslinks['passed'],scope='scientific study not run or not yet terminal')
    recovery=recovery_verification()
    after=resource.getrusage(resource.RUSAGE_CHILDREN);used=time.process_time()-start+after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime
    rec=dict(protected_files=len(baseline),protected_failures=bad,frozen_manifest_passed=frozen.returncode==0,frozen_log=frozen.stdout+frozen.stderr,companions=companions,completed_manifests_verified=len(seals),manifest_errors=errors,manifest_directories=seals,target_gate_provenance=provenance,passed=not bad and frozen.returncode==0 and all(r['passed'] for r in companions) and not errors and all(r['actual_gate_passed'] for r in provenance),CPU_seconds=used)
    rec.update(scientific_crosslinks=crosslinks,independent_policy_scores=independent_scores,operational_recovery=recovery,passed=bool(rec['passed'] and crosslinks['passed'] and independent_scores['passed'] and recovery['passed']))
    write_json(OUT/(label+'.json'),rec);charge(dict(key=label,exit_code=0 if rec['passed'] else 1,CPU_seconds=used+1));print(json.dumps({k:v for k,v in rec.items() if k not in ['manifest_directories','target_gate_provenance','frozen_log']},indent=2));return rec


if __name__=='__main__':
    import sys
    if not run(sys.argv[1] if len(sys.argv)>1 else 'release-checks')['passed']:raise SystemExit(1)
