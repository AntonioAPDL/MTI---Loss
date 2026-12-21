"""Reuse the 99 frozen B2R checks in private software roots; add B3 checks."""
import importlib,json,os,time,unittest
from pathlib import Path
from .common import OUT,ROOT,read,write,sha,safe,git,accounting,preservation

def run():
 dest=OUT/'tests'/str(time.time_ns());dest.mkdir(parents=True);compat=dest/'B2R-compatibility';compat.mkdir()
 write(compat/'AUTHOR_AUTHORIZATION.json',dict(fresh_allocation=True,total_CPU_hours=64,engineering_CPU_hours=6,scope='Software compatibility fixture only; all actual work charged to B3 80h'))
 (compat/'usage.jsonl').write_text('');write(compat/'baseline.json',read(OUT/'baseline.json'))
 names=['common','study','engineering','calibration','science','diagnostics','pipeline','tests','validation','decomposition','reporting','delivery']
 modules=[importlib.import_module('research.bayesian_population.stage_b2r_precision_tail_diagnosis.'+n) for n in names]
 for module in modules:
  if hasattr(module,'OUT'):module.OUT=compat
  if hasattr(module,'safe'):module.safe=safe
  if hasattr(module,'preservation'):module.preservation=preservation
 common=modules[0];common.safe=safe
 # The old unit guard remains a 64h software fixture; it grants no allocation.
 verdict,legacy_path=modules[names.index('validation')].run()
 from . import tests,correction_tests
 suite=unittest.TestSuite([unittest.defaultTestLoader.loadTestsFromModule(m) for m in [tests,correction_tests]])
 with (dest/'B3-tests.log').open('x') as f:r=unittest.TextTestRunner(stream=f,verbosity=2).run(suite)
 good=verdict['status']=='PASS' and r.wasSuccessful()
 result=dict(status='PASS' if good else 'FAIL',source_commit=git('rev-parse','HEAD'),source_files={str(p.relative_to(ROOT)):sha(p) for p in (ROOT/'research/bayesian_population/stage_b3_target_oriented_evaluation').rglob('*.py') if '__pycache__' not in p.parts},inherited_tests=verdict['distinct_tests'],new_tests=r.testsRun,distinct_tests=verdict['distinct_tests']+r.testsRun,failures=verdict['failures']+len(r.failures),errors=verdict['errors']+len(r.errors),skipped=verdict['skipped']+[str(s) for s in r.skipped],legacy_log=str(legacy_path/'tests.log'),new_log=str(dest/'B3-tests.log'),new_log_SHA256=sha(dest/'B3-tests.log'),preservation=preservation(),budget_scope='All actual CPU including inherited tests charged once to fresh B3; original B2R files and ledger read only')
 write(dest/'verdict.json',result);write('TESTS-'+dest.name+'.json',result);print(json.dumps(result),flush=True)
 if not good:raise RuntimeError('Preserved test failure; scientific execution not yet valid')
 return result
if __name__=='__main__':
 with accounting('B3-release-validation'):run()
