"""Software gate receipt, explicitly separate from scientific qualification."""
import json,re
from .worker import OUT,source_map
from .comparison_fit import sources
from ..storage import sha,verify,write_json


def run():
    previous=json.loads((OUT/'verification/summary.json').read_text());required=[];unavailable=[]
    for r in previous['checks']:
        if r['check']=='allocation-UBSan-build':
            text=(OUT/'verification/ubsan-build.log').read_text()
            if r['exit_code']==0 or 'libubsan' not in text:raise RuntimeError('unexplained sanitizer status')
            unavailable.append(dict(check=r['check'],status='UNAVAILABLE',reason='host UBSan runtime library missing',log_sha256=sha(OUT/'verification/ubsan-build.log')));continue
        if r['exit_code']!=0:raise RuntimeError('required previous check failed: '+r['check'])
        p=OUT/'verification'/(r['check']+'.log')
        if r.get('log_sha256') and sha(p)!=r['log_sha256']:raise RuntimeError('changed verification log')
        required.append(r)
    final=OUT/'final-complete-tests.log';text=final.read_text()
    if not re.search(r'Ran 24 tests in [0-9.]+s\s+OK\s*$',text):raise RuntimeError('final suite did not pass all24 methods')
    guard=json.loads((OUT/'guarded-build/summary.json').read_text())
    if not guard['passed'] or guard['source_sha256']!=sha(__import__('pathlib').Path(__file__).with_name('allocation.cpp')):raise RuntimeError('guarded allocation check stale/failed')
    verify(OUT/'iid-stream-recheck');iid=json.loads((OUT/'iid-stream-recheck/summary.json').read_text())
    if not iid['all_six_model_purpose_seeds_distinct']:raise RuntimeError('posterior model streams not separated')
    scaling=json.loads((OUT/'scaling-final.json').read_text())
    if not scaling['bitwise_identical']:raise RuntimeError('serial/parallel mismatch')
    rec=dict(scope='required software/regression/tractable-oracle checks only; NOT posterior qualification, model adequacy or scientific superiority',software_checks_passed=True,new_methods=24,final_suite_sha256=sha(final),legacy_checks=required,original_all_checks_flag=previous['passed'],original_flag_explanation='retains optional unavailable sanitizer build; it is not silently rewritten',optional_unavailable=unavailable,guarded_native_check=guard,independent_model_stream_recheck_sha256=sha(OUT/'iid-stream-recheck/manifest.json'),serial_parallel_bitwise_equal=True,sampler_sources=source_map(),fitter_sources=sources())
    write_json(OUT/'software-validation-verdict.json',rec);print(json.dumps(rec,indent=2));return rec


if __name__=='__main__':run()
